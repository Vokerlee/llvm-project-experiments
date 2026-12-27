//===- X86FMAOrder.h - Bound live broadcasts before register allocation ---===//
//
// Part of the LLVM Project, under the Apache License v2.0 with LLVM Exceptions.
// See https://llvm.org/LICENSE.txt for license information.
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
//
//===----------------------------------------------------------------------===//

#ifndef LLVM_LIB_TARGET_X86_X86FMAORDER_H
#define LLVM_LIB_TARGET_X86_X86FMAORDER_H

#include "MCTargetDesc/X86MCTargetDesc.h"
#include "llvm/ADT/SmallVector.h"
#include "llvm/CodeGen/MachineInstr.h"
#include "llvm/CodeGen/ScheduleDAGInstrs.h"
#include "llvm/CodeGen/ScheduleDAGMutation.h"
#include "llvm/Support/CommandLine.h"
#include "llvm/Support/raw_ostream.h"

namespace llvm {
namespace {

static cl::opt<bool> X86OrderBroadcasts(
    "x86-order-fma-broadcasts", cl::Hidden, cl::init(false),
    cl::desc("Limit simultaneous YMM broadcasts in rectangular FMA regions"));

static cl::opt<bool> X86ReportBroadcasts(
    "x86-report-fma-broadcasts", cl::Hidden, cl::init(false),
    cl::desc("Report rectangular FMA scheduling constraints"));

class X86FMAOrder final : public ScheduleDAGMutation {
  using Units = SmallVector<SUnit *, 16>;

  static bool containsPair(const Units &Fused, Register A, Register B) {
    unsigned Count = 0;
    for (auto *SU : Fused) {
      auto *MI = SU->getInstr();
      Register X = MI->getOperand(2).getReg();
      Register Y = MI->getOperand(3).getReg();
      Count += (X == A && Y == B) || (X == B && Y == A);
    }
    return Count == 1;
  }

public:
  void apply(ScheduleDAGInstrs *DAG) override {
    Units Broadcasts, Loads, Fused;
    for (auto &SU : DAG->SUnits) {
      auto *MI = SU.getInstr();
      switch (MI->getOpcode()) {
      case X86::VBROADCASTSSYrm:
        Broadcasts.push_back(&SU);
        break;
      case X86::VMOVAPSYrm:
        Loads.push_back(&SU);
        break;
      case X86::VFMADD231PSYr:
        if (MI->mayRaiseFPException())
          return;
        Fused.push_back(&SU);
        break;
      default:
        continue;
      }
      if (!MI->getOperand(0).getReg().isVirtual() || MI->isBundled())
        return;
    }
    const unsigned Rows = Broadcasts.size();
    const unsigned Cols = Loads.size();
    const unsigned Acc = Fused.size();
    // Sixteen YMM names are available for these VEX instructions in
    // 64-bit mode. This is a local pressure model, not an allocator.
    if (Rows <= Cols || Cols < 2 || Acc > 16 || Rows > 16 ||
        Acc != Rows * Cols || Acc + Rows + 1 <= 16 || Acc + Cols + 1 > 16)
      return;

    Units Sequence, Previous;
    for (auto *Row : Broadcasts) {
      const auto A = Row->getInstr()->getOperand(0).getReg();
      for (auto *Col : Loads) {
        const auto B = Col->getInstr()->getOperand(0).getReg();
        if (!containsPair(Fused, A, B))
          return;
      }
      Sequence.push_back(Row);
      for (auto *SU : Fused) {
        auto *MI = SU->getInstr();
        if (MI->getOperand(2).getReg() == A || MI->getOperand(3).getReg() == A)
          Sequence.push_back(SU);
      }
    }

    // Validate the proposed partial order before inserting any edges.
    // The existing dependency DAG remains authoritative. Nothing is
    // deleted, and the original scheduler still chooses the load order.
    if (Sequence.size() != Rows + Acc)
      return;
    for (unsigned I = 0; I < Sequence.size(); ++I)
      for (unsigned J = 0; J < I; ++J)
        if (Sequence[I] == Sequence[J] ||
            !DAG->canAddEdge(Sequence[I], Sequence[J]))
          return;

    unsigned Edges = 0;
    for (auto *SU : Sequence) {
      if (SU->getInstr()->getOpcode() == X86::VBROADCASTSSYrm) {
        for (auto *Pred : Previous) {
          if (!DAG->addEdge(SU, SDep(Pred, SDep::Artificial)))
            return;
          ++Edges;
        }
        Previous.clear();
      } else {
        Previous.push_back(SU);
      }
    }
    if (X86ReportBroadcasts)
      errs() << "FMA-ORDER " << Rows << ' ' << Cols << ' ' << Acc + Rows + 1
             << ' ' << Acc + Cols + 1 << ' ' << Edges << '\n';
  }
};

} // namespace
} // namespace llvm

#endif
