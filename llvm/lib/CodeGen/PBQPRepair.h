//===- PBQPRepair.h - Local post-solve register exchanges --------*- C++
//-*-===//
//
// Part of the LLVM Project, under the Apache License v2.0 with LLVM Exceptions.
// See https://llvm.org/LICENSE.txt for license information.
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
//===----------------------------------------------------------------------===//

#ifndef LLVM_LIB_CODEGEN_PBQPREPAIR_H
#define LLVM_LIB_CODEGEN_PBQPREPAIR_H

#include "llvm/ADT/DenseMap.h"
#include "llvm/ADT/STLExtras.h"
#include "llvm/ADT/SmallVector.h"
#include "llvm/CodeGen/RegAllocPBQP.h"
#include "llvm/Support/raw_ostream.h"
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>

namespace llvm::PBQP::RegAlloc {

// The native reductions replace costs. Retain the immutable pooled tables
// before invoking solve() and discard this view before destroying the graph.
class InterferenceRepair {
  struct Arc {
    unsigned Other;
    PBQPRAGraph::MatrixPtr Table;
    bool Reversed;
    bool forbids(unsigned Mine, unsigned Theirs) const {
      return (Reversed ? (*Table)[Theirs][Mine] : (*Table)[Mine][Theirs]) != 0;
    }
  };

  struct Vertex {
    PBQPRAGraph::VectorPtr Costs;
    std::vector<Arc> Adj;
    unsigned Choice;
  };

  std::vector<Vertex> Nodes;
  bool Supported = true;
  unsigned NumTables = 0;
  unsigned Tried = 0;
  unsigned Accepted = 0;
  unsigned Moved = 0;

  // Return the cheapest nonspill option satisfying the current boundary.
  // An empty domain means that this particular greedy repair failed.
  unsigned replacement(unsigned I) const {
    const auto &V = Nodes[I];
    unsigned Best = 0;
    for (unsigned A = 1; A < V.Costs->getLength(); ++A) {
      if (!std::isfinite((*V.Costs)[A]) ||
          (Best && (*V.Costs)[A] >= (*V.Costs)[Best]))
        continue;
      if (llvm::none_of(V.Adj, [&](const Arc &E) {
            return E.forbids(A, Nodes[E.Other].Choice);
          }))
        Best = A;
    }
    return Best;
  }

  // Force one register. Only direct blockers can move. They see the forced
  // register and all earlier replacements. Never introduce a new spill.
  void rescue(unsigned I, unsigned MaxMoved) {
    auto &Center = Nodes[I];
    using Edit = std::pair<unsigned, unsigned>;
    SmallVector<Edit, 8> Best;
    double BestGain = 0;
    for (unsigned A = 1; A < Center.Costs->getLength(); ++A) {
      if (!std::isfinite((*Center.Costs)[A]))
        continue;
      ++Tried;
      SmallVector<Edit, 8> Undo;
      Center.Choice = A;
      Undo.emplace_back(I, 0);
      bool Feasible = true;
      double Gain = double((*Center.Costs)[0]) - (*Center.Costs)[A];
      for (const Arc &E : Center.Adj) {
        auto &V = Nodes[E.Other];
        if (!E.forbids(A, V.Choice))
          continue;
        if (Undo.size() == MaxMoved || V.Choice == 0) {
          Feasible = false;
          break;
        }
        unsigned Next = replacement(E.Other);
        if (!Next) {
          Feasible = false;
          break;
        }
        Gain += double((*V.Costs)[V.Choice]) - (*V.Costs)[Next];
        Undo.emplace_back(E.Other, V.Choice);
        V.Choice = Next;
      }
      if (Feasible && Gain > BestGain) {
        BestGain = Gain;
        Best.clear();
        for (const auto &Edit : Undo)
          Best.emplace_back(Edit.first, Nodes[Edit.first].Choice);
      }
      for (auto [J, Old] : Undo)
        Nodes[J].Choice = Old;
    }
    if (Best.empty())
      return;
    for (auto [J, A] : Best)
      Nodes[J].Choice = A;
    ++Accepted;
    Moved += Best.size();
  }

  using ChoiceChange = std::pair<unsigned, unsigned>;
  using Changes = SmallVector<ChoiceChange, 8>;
  static constexpr unsigned Inactive = std::numeric_limits<unsigned>::max();

  // All proposals in a sweep read the same assignment. Commit one best
  // strictly improving change, then rebuild the proposals.
  bool improve(bool Chains, bool Stars) {
    std::vector<unsigned> Trial(Nodes.size(), Inactive);
    Changes Best;
    double BestGain = 1e-6;
    auto clear = [&](const Changes &Edit) {
      for (const auto &Item : Edit)
        Trial[Item.first] = Inactive;
    };
    auto consider = [&](const Changes &Edit) {
      double Gain = 0;
      for (auto [I, A] : Edit) {
        const auto &V = Nodes[I];
        Gain += double((*V.Costs)[V.Choice]) - (*V.Costs)[A];
      }
      if (Gain <= BestGain)
        return;
      for (auto [I, A] : Edit)
        for (const Arc &E : Nodes[I].Adj) {
          auto B = Trial[E.Other];
          if (E.forbids(A, B == Inactive ? Nodes[E.Other].Choice : B))
            return;
        }
      BestGain = Gain;
      Best = Edit;
    };

    if (Chains) {
      for (unsigned I = 0; I < Nodes.size(); ++I) {
        const auto &Root = Nodes[I];
        if (!Root.Choice)
          continue;
        for (unsigned A = 1; A < Root.Costs->getLength(); ++A) {
          if ((*Root.Costs)[A] >= (*Root.Costs)[Root.Choice])
            continue;
          ++Tried;
          Changes Edit{{I, A}};
          Trial[I] = A;
          // Infer the departing register from the original hard-conflict
          // matrix. Do not equate numerically identical option indices.
          bool Valid = true;
          for (unsigned K = 0; Valid && K < Edit.size(); ++K) {
            const auto [U, Next] = Edit[K];
            const auto &From = Nodes[U];
            for (const Arc &E : From.Adj) {
              const auto &To = Nodes[E.Other];
              const auto B = Trial[E.Other];
              if (!E.forbids(Next, B == Inactive ? To.Choice : B))
                continue;
              if (B != Inactive || !To.Choice) {
                Valid = false;
                break;
              }
              unsigned Alt = 0;
              for (unsigned C = 1; C < To.Costs->getLength(); ++C) {
                if (!std::isfinite((*To.Costs)[C]) ||
                    !E.forbids(From.Choice, C))
                  continue;
                if (Alt) {
                  Alt = 0;
                  break;
                }
                Alt = C;
              }
              if (!Alt) {
                Valid = false;
                break;
              }
              Trial[E.Other] = Alt;
              Edit.emplace_back(E.Other, Alt);
            }
          }
          if (Valid)
            consider(Edit);
          clear(Edit);
        }
      }
    }

    if (Stars) {
      // Group register requests by their sole holder. It is profitable
      // to release one register if two compatible requests can share it.
      std::vector<Changes> Offers(Nodes.size());
      for (unsigned I = 0; I < Nodes.size(); ++I) {
        const auto &V = Nodes[I];
        if (V.Choice)
          continue;
        for (unsigned A = 1; A < V.Costs->getLength(); ++A) {
          if (!std::isfinite((*V.Costs)[A]))
            continue;
          unsigned Holder = Inactive;
          for (const Arc &E : V.Adj)
            if (E.forbids(A, Nodes[E.Other].Choice)) {
              if (Holder != Inactive) {
                Holder = Inactive;
                break;
              }
              Holder = E.Other;
            }
          if (Holder != Inactive && Nodes[Holder].Choice &&
              (*Nodes[Holder].Costs)[0] < std::numeric_limits<PBQPNum>::max())
            Offers[Holder].emplace_back(I, A);
        }
      }
      for (unsigned H = 0; H < Offers.size(); ++H) {
        const auto &Group = Offers[H];
        Trial[H] = 0;
        for (unsigned K = 0; K < Group.size(); ++K) {
          const auto [I, A] = Group[K];
          Trial[I] = A;
          for (unsigned L = 0; L < K; ++L) {
            const auto [J, B] = Group[L];
            if (I == J)
              continue;
            ++Tried;
            Trial[J] = B;
            consider(Changes{{H, 0}, {I, A}, {J, B}});
            Trial[J] = Inactive;
          }
          Trial[I] = Inactive;
        }
        Trial[H] = Inactive;
      }
    }
    if (Best.empty())
      return false;
    for (auto [I, A] : Best)
      Nodes[I].Choice = A;
    ++Accepted;
    Moved += Best.size();
    return true;
  }

public:
  explicit InterferenceRepair(const PBQPRAGraph &G) {
    for (auto I : G.nodeIds()) {
      if (I != Nodes.size()) {
        Supported = false;
        return;
      }
      Nodes.push_back({G.getNodeCostsPtr(I), {}, 0});
    }
    DenseMap<const PBQPRAGraph::Matrix *, bool> Seen;
    for (auto E : G.edgeIds()) {
      auto M = G.getEdgeCostsPtr(E);
      if (Seen.try_emplace(M.get(), true).second) {
        ++NumTables;
        for (unsigned A = 0; A < M->getRows(); ++A)
          for (unsigned B = 0; B < M->getCols(); ++B)
            if ((*M)[A][B] != 0 &&
                (*M)[A][B] != std::numeric_limits<PBQPNum>::infinity())
              Supported = false;
      }
      unsigned I = G.getEdgeNode1Id(E), J = G.getEdgeNode2Id(E);
      Nodes[I].Adj.push_back({J, M, false});
      Nodes[J].Adj.push_back({I, M, true});
    }
  }

  void apply(Solution &S, unsigned MaxMoved, bool Chains, bool Stars) {
    if (!Supported || !(MaxMoved || Chains || Stars))
      return;
    for (unsigned I = 0; I < Nodes.size(); ++I) {
      auto &V = Nodes[I];
      V.Choice = S.getSelection(I);
      if (!std::isfinite((*V.Costs)[V.Choice])) {
        Supported = false;
        return;
      }
    }
    for (const auto &V : Nodes)
      for (const Arc &E : V.Adj)
        if (E.forbids(V.Choice, Nodes[E.Other].Choice)) {
          Supported = false;
          return;
        }
    if (MaxMoved)
      for (unsigned I = 0; I < Nodes.size(); ++I)
        if (Nodes[I].Choice == 0)
          rescue(I, MaxMoved);
    if (Chains || Stars)
      for (unsigned Sweep = 0; Sweep != 8; ++Sweep)
        if (!improve(Chains, Stars))
          break;
    if (Accepted)
      for (unsigned I = 0; I < Nodes.size(); ++I)
        S.setSelection(I, Nodes[I].Choice);
  }

  void report(raw_ostream &OS) const {
    OS << ' ' << Supported << ' ' << NumTables << ' ' << Tried << ' '
       << Accepted << ' ' << Moved;
  }
};

inline Solution solveWithRepair(PBQPRAGraph &G, unsigned Round,
                                unsigned MaxMoved, bool Report, bool Chains, bool Stars) {
  if (!Report && !MaxMoved && !Chains && !Stars)
    return solve(G);
  using Clock = std::chrono::steady_clock;
  auto Start = Clock::now();
  InterferenceRepair Repair(G);
  auto Prepared = Clock::now();
  Solution S = solve(G);
  auto Solved = Clock::now();
  SmallVector<unsigned, 64> Before;
  if (Report)
    for (auto I : G.nodeIds())
      Before.push_back(S.getSelection(I));
  auto BeginRepair = Clock::now();
  Repair.apply(S, MaxMoved, Chains, Stars && Round == 0);
  auto Done = Clock::now();
  if (Report) {
    auto NS = [](auto D) {
      return std::chrono::duration_cast<std::chrono::nanoseconds>(D).count();
    };
    errs() << "PBQP-ROUND " << Round << ' ' << NS(Prepared - Start) << ' '
           << NS(Solved - Prepared) << ' ' << NS(Done - BeginRepair);
    Repair.report(errs());
    errs() << " before";
    for (auto A : Before)
      errs() << ' ' << A;
    errs() << " after";
    for (auto I : G.nodeIds())
      errs() << ' ' << S.getSelection(I);
    errs() << '\n';
  }
  return S;
}

} // namespace llvm::PBQP::RegAlloc
#endif
