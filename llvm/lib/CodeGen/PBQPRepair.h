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

  void apply(Solution &S, unsigned MaxMoved) {
    if (!Supported || !MaxMoved)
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
    for (unsigned I = 0; I < Nodes.size(); ++I)
      if (Nodes[I].Choice == 0)
        rescue(I, MaxMoved);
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
                                unsigned MaxMoved, bool Report) {
  if (!Report && !MaxMoved)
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
  Repair.apply(S, MaxMoved);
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
