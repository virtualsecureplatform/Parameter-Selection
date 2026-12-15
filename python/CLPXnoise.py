#!/usr/bin/env python3
"""Command-line CLPX scheme-switch noise estimator."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent
_REPO_ROOT = _SCRIPT_DIR.parent
sys.path[:0] = [str(_REPO_ROOT), str(_SCRIPT_DIR)]

try:
    from python.noiseestimation.clpx import (  # noqa: E402
        NEG_INF,
        estimate_clpx_multiplication_depth,
        estimate_clpx_to_tlwes,
        estimate_tlwes_to_clpx,
        estimate_switched_product,
        format_log2,
        pbs_input_margin_log2,
        reverse_lvl2_pbs_variance,
        reverse_envelope,
    )
    from python.noiseestimation.params import clpx as params  # noqa: E402
except ModuleNotFoundError as exc:
    if exc.name != "python":
        raise
    from noiseestimation.clpx import (  # type: ignore[no-redef] # noqa: E402
        NEG_INF,
        estimate_clpx_multiplication_depth,
        estimate_clpx_to_tlwes,
        estimate_tlwes_to_clpx,
        estimate_switched_product,
        format_log2,
        pbs_input_margin_log2,
        reverse_lvl2_pbs_variance,
        reverse_envelope,
    )
    from noiseestimation.params import clpx as params  # type: ignore[no-redef] # noqa: E402


def parse_args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(
        description="Estimate TFHEpp CLPX scheme-switching noise by composing TFHE operations."
    )
    ap.add_argument(
        "--direction",
        choices=(
            "pipeline",
            "all",
            "both",
            "tlwes-to-clpx",
            "clpx-to-tlwes",
            "multiplication",
            "switched-multiplication",
        ),
        default="both",
    )
    ap.add_argument("--validbit", type=int, default=8)
    ap.add_argument("--num-multi", type=int, default=4)
    ap.add_argument(
        "--shift",
        type=int,
        help="TFHEpp template shift; paper shiftnum is shift+1",
    )
    ap.add_argument(
        "--shiftnum",
        type=int,
        help="paper shiftnum value; mutually exclusive with --shift",
    )
    ap.add_argument(
        "--w",
        type=int,
        help="Delta_b truncation width; default is the full torus width unless --paper-ss2clpx is used",
    )
    ap.add_argument(
        "--paper-ss2clpx",
        action="store_true",
        help="use Nagai et al. TFHE->CLPX settings: base=2, w=20, shiftnum=5",
    )
    ap.add_argument(
        "--batch-size",
        type=int,
        help="CLPX->TFHE block size; must equal (numdigit-1)*basebit (default: derived)",
    )
    ap.add_argument("--numdigit", type=int, default=9)
    ap.add_argument("--basebit", type=int, default=2)
    ap.add_argument(
        "--carry-mode",
        choices=("legacy", "single"),
        default="legacy",
        help="three-PBS carry for two-bit digits or single-PBS carry for four-bit digits",
    )
    ap.add_argument(
        "--compare-reverse-options",
        action="store_true",
        help="compare current and basebit=4 reverse paths",
    )
    ap.add_argument(
        "--reverse-tuned-lvl2",
        action="store_true",
        help="use the reverse-only four-row Bgbit=10 lvl2 PBS output preset",
    )
    ap.add_argument(
        "--max-mults",
        type=int,
        default=16,
        help="maximum CLPXMult count to print in multiplication-depth mode",
    )
    ap.add_argument(
        "--mult-chain",
        choices=("fresh", "square"),
        default="fresh",
        help="fresh multiplies the accumulated ciphertext by a fresh switched ciphertext; square repeatedly squares",
    )
    ap.add_argument(
        "--message-bound",
        type=float,
        help="absolute bound on CLPX plaintext digit values during multiplication; default is p-1",
    )
    ap.add_argument(
        "--D",
        type=float,
        default=6.0,
        help="Gaussian tail parameter used for multiplication-depth OK/FAIL margins",
    )
    ap.add_argument(
        "--input-log2-var",
        type=float,
        help="override input variance for the selected direction; use separate runs for different overrides",
    )
    return ap.parse_args()


def resolve_switch_args(args: argparse.Namespace) -> None:
    if args.shift is not None and args.shiftnum is not None:
        raise SystemExit("--shift and --shiftnum are mutually exclusive")
    if args.shiftnum is not None:
        if args.shiftnum <= 0:
            raise SystemExit("--shiftnum must be positive")
        shift = args.shiftnum - 1
    elif args.shift is not None:
        if args.shift < 0:
            raise SystemExit("--shift must be non-negative")
        shift = args.shift
    elif args.paper_ss2clpx:
        shift = 4
    else:
        shift = 0

    if args.w is not None and args.w <= 0:
        raise SystemExit("--w must be positive")
    w = args.w
    if args.paper_ss2clpx and w is None:
        w = 20

    if args.direction == "pipeline":
        w = w or 20
        if args.shift is None and args.shiftnum is None:
            shift = w // 4 - 1
    args.effective_shift = shift
    args.effective_w = w
    args.effective_shiftnum = shift + 1
    args.switch_iksP = params.lvl10param
    if args.paper_ss2clpx:
        args.switch_iksP = params.lvl1hparam
        args.switch_bkP = params.SS2CLPXlvlh2param
        args.switch_sskP = params.SS2CLPXlvl22param
        args.switch_clpxP = params.SS2CLPXlvl2param
        args.switch_label = "SS2CLPX paper path"
    else:
        args.switch_bkP = params.lvl02param
        args.switch_sskP = params.lvl22param
        args.switch_clpxP = params.lvl2param
        args.switch_label = "TFHEpp default CLPX path"


def _fmt_prob(log2_prob: float) -> str:
    if log2_prob == NEG_INF:
        return "2^-inf"
    return f"2^{log2_prob:.2f}"


def print_tlwes_to_clpx(args: argparse.Namespace) -> None:
    input_var = None
    if args.input_log2_var is not None and args.direction != "both":
        input_var = 2.0 ** args.input_log2_var
    est = estimate_tlwes_to_clpx(
        validbit=args.validbit,
        num_multi=args.num_multi,
        shift=args.effective_shift,
        w=args.effective_w,
        iksP=args.switch_iksP,
        bkP=args.switch_bkP,
        sskP=args.switch_sskP,
        input_variance=input_var,
    )
    print("TLWES2CLPXIKS")
    print(
        "  TFHEpp path: "
        f"{args.switch_iksP.domainP.__name__} TLWEs -> "
        f"{args.switch_iksP.targetP.__name__} IKS -> "
        f"{args.switch_bkP.__name__} many-LUT PBS -> "
        f"{args.switch_bkP.targetP.__name__} packing"
    )
    print(
        f"  parameter path: {args.switch_label}; CLPX base={args.switch_clpxP.plain_modulus}; "
        f"shift={args.effective_shift}; shiftnum={args.effective_shiftnum}; "
        f"w={args.effective_w or 'full'}"
    )
    print(f"  input log2(V):              {format_log2(est.input_variance)}")
    print(f"  after IKS log2(V):          {format_log2(est.iks_variance)}")
    iks_margin = pbs_input_margin_log2(
        args.switch_bkP,
        est.iks_variance,
        num_out=args.num_multi,
        input_plain_modulus=args.switch_iksP.domainP.plain_modulus,
    )
    print(f"  PBS semantic margin:        {iks_margin:.2f} bits")
    print(f"  PBS output log2(V):         {format_log2(est.pbs_variance)}")
    print(f"  Delta_b approx log2(V):     {format_log2(est.approximation_variance)}")
    print(
        f"  packing inputs:             {est.temp_tlwe_count} TLWEs, "
        f"max {est.max_terms_per_temp} PBS terms/TLWE"
    )
    print(f"  max packing input log2(V):  {format_log2(est.max_packed_input_variance)}")
    print(f"  CLPX coeff log2(V):         {format_log2(est.packed_variance)}")
    print(f"  CLPX digit-value log2(V):   {format_log2(est.clpx_value_variance)}")
    print(f"  estimated digit fail:       {_fmt_prob(est.log2_failure)}")


def print_clpx_to_tlwes(args: argparse.Namespace) -> None:
    input_var = None
    if args.input_log2_var is not None and args.direction != "both":
        input_var = 2.0 ** args.input_log2_var
    reverse_bkP02 = (
        params.CLPX2TFHElvlh2param
        if args.reverse_tuned_lvl2
        else params.lvlh2param
    )
    est = estimate_clpx_to_tlwes(
        validbit=args.validbit,
        batch_size=args.batch_size,
        numdigit=args.numdigit,
        basebit=args.basebit,
        carry_mode=args.carry_mode,
        bkP02=reverse_bkP02,
        input_variance=input_var,
    )
    print("CLPX2TLWESIKSanybit")
    print("  TFHEpp path: lvl2 CLPX -> two Fid PBS + rounded-digit PBS -> HomDecomp -> lvl1 PBS")
    print(f"  input CLPX coeff log2(V):   {format_log2(est.input_variance)}")
    print(f"  lvlh2 PBS output log2(V):   {format_log2(est.pbs02_variance)}")
    print(f"  sumpra log2(V):             {format_log2(est.sumpra_variance)}")
    print(f"  max HomDecomp sum log2(V):  {format_log2(est.max_homdecomp_sum_variance)}")
    print(f"  max internal PBS in log2(V): {format_log2(est.max_internal_pbs_input_variance)}")
    print(f"  max final PBS in log2(V):   {format_log2(est.max_final_pbs_input_variance)}")
    print(f"  rounded-digit margin:       {est.rounded_digit_margin_bits:.2f} bits")
    print(f"  HomDecomp margin:           {est.homdecomp_margin_bits:.2f} bits")
    print(f"  final extraction margin:    {est.final_extraction_margin_bits:.2f} bits")
    print(f"  carry margin:               {est.carry_margin_bits:.2f} bits")
    print(f"  produced TLWEs:             {est.produced_tlwes}")
    print(
        "  PBS counts:                 "
        f"Fid/round={est.fid_round_pbs_count}, "
        f"HomDecomp={est.homdecomp_pbs_count}, "
        f"extract={est.bit_extraction_pbs_count}, "
        f"carry={est.carry_pbs_count}, total={est.total_pbs_count}"
    )
    print(f"  output TLWE log2(V):        {format_log2(est.output_variance)}")
    print(f"  semantic error estimate:     {_fmt_prob(est.semantic_log2_failure)}")
    print(f"  output decrypt fail:        {_fmt_prob(est.log2_failure)}")


def print_reverse_option_comparison(args: argparse.Namespace) -> None:
    configurations = (
        ("b2-default", 9, 2, "legacy", params.lvlh2param),
        ("b2-tuned", 9, 2, "legacy", params.CLPX2TFHElvlh2param),
        ("b4-default", 5, 4, "single", params.lvlh2param),
        ("b4-tuned", 5, 4, "single", params.CLPX2TFHElvlh2param),
    )
    print("CLPX2TFHE reverse-path comparison (16-bit blocks)")
    print(
        "option       PBS  Fid/rnd  Hom  extract  carry  "
        "round_m  hom_m  extract_m  carry_m  semantic_fail"
    )
    print("-" * 111)
    for label, numdigit, basebit, carry_mode, bkP02 in configurations:
        estimate = estimate_clpx_to_tlwes(
            validbit=args.validbit,
            batch_size=16,
            numdigit=numdigit,
            basebit=basebit,
            carry_mode=carry_mode,
            bkP02=bkP02,
            input_variance=(None if args.input_log2_var is None
                            else 2.0**args.input_log2_var),
        )
        print(
            f"{label:<11} {estimate.total_pbs_count:4d} "
            f"{estimate.fid_round_pbs_count:8d} "
            f"{estimate.homdecomp_pbs_count:4d} "
            f"{estimate.bit_extraction_pbs_count:8d} "
            f"{estimate.carry_pbs_count:6d} "
            f"{estimate.rounded_digit_margin_bits:7.2f} "
            f"{estimate.homdecomp_margin_bits:6.2f} "
            f"{estimate.final_extraction_margin_bits:9.2f} "
            f"{estimate.carry_margin_bits:7.2f} "
            f"{_fmt_prob(estimate.semantic_log2_failure):>13}"
        )

    print("\nreverse lvl2 PBS gadget sweep (four rows)")
    print("Bgbit  log2(V)")
    candidates = [
        (bgbit, reverse_lvl2_pbs_variance(bgbit))
        for bgbit in range(8, 13)
    ]
    selected = min(candidates, key=lambda candidate: candidate[1])[0]
    for bgbit, variance in candidates:
        suffix = "  selected" if bgbit == selected else ""
        print(f"{bgbit:5d}  {format_log2(variance):>7}{suffix}")


def print_multiplication(args: argparse.Namespace) -> None:
    switch_est = None
    input_var = None
    if args.input_log2_var is not None and args.direction in {
        "multiplication",
        "switched-multiplication",
    }:
        input_var = 2.0 ** args.input_log2_var
        source = f"manual --input-log2-var={args.input_log2_var:g}"
    else:
        switch_est = estimate_tlwes_to_clpx(
            validbit=args.validbit,
            num_multi=args.num_multi,
            shift=args.effective_shift,
            w=args.effective_w,
            iksP=args.switch_iksP,
            bkP=args.switch_bkP,
            sskP=args.switch_sskP,
        )
        input_var = switch_est.packed_variance
        source = (
            "TLWES2CLPXIKS output "
            f"(validbit={args.validbit}, num_multi={args.num_multi}, "
            f"shift={args.effective_shift}, w={args.effective_w or 'full'})"
        )
    est = estimate_clpx_multiplication_depth(
        initial_coefficient_variance=input_var,
        validbit=args.validbit,
        num_multi=args.num_multi,
        shift=args.effective_shift,
        w=args.effective_w,
        max_multiplications=args.max_mults,
        chain=args.mult_chain,
        P=args.switch_clpxP,
        iksP=args.switch_iksP,
        bkP=args.switch_bkP,
        sskP=args.switch_sskP,
        message_bound=args.message_bound,
        d=args.D,
        model="paper" if args.paper_ss2clpx else "tfhepp",
    )
    print("CLPXMult depth estimate")
    print("  TFHEpp path: TRLWEMultWithoutRelinerizationCLPX + Relinearization")
    print(
        f"  parameter path: {args.switch_label}; CLPX base={args.switch_clpxP.plain_modulus}; "
        f"shift={args.effective_shift}; shiftnum={args.effective_shiftnum}; "
        f"w={args.effective_w or 'full'}"
    )
    if args.paper_ss2clpx:
        print("  multiplication noise model: CLPX coefficient model with TFHEpp q/4 half-step")
        print(
            "  relinearization decomposition: "
            f"levels={args.switch_clpxP.l}, base={args.switch_clpxP.B}"
        )
    else:
        print("  caveat: approximate digit-value model with fixed plaintext bound")
    print(f"  initial source: {source}")
    if switch_est is not None:
        if args.paper_ss2clpx:
            print("  direct post-switch CLPXMult path: TFHEpp SS2CLPX base-2 test passes")
        else:
            print(
                "  caveat: default TFHEpp TLWES2CLPXIKS output is not a supported "
                "direct CLPXMult input; use --paper-ss2clpx for the paper path"
            )
        print(
            f"  switch output coeff log2(V): {format_log2(switch_est.packed_variance)}; "
            f"digit fail {_fmt_prob(switch_est.log2_failure)}"
        )
    print(f"  chain={est.chain} message_bound={est.message_bound:g} D={est.d:g}")
    print(f"  initial CLPX coeff log2(V): {format_log2(est.initial_coefficient_variance)}")
    if not args.paper_ss2clpx:
        print(f"  relin coeff log2(V):        {format_log2(est.relin_coefficient_variance)}")
    header = (
        "mults  log2(CLPX V)  log2(C2T V)  margin   per position   union         status"
        if args.paper_ss2clpx
        else "mults  log2(coeff V)  log2(value V)  margin  log2(p_fail)  status"
    )
    print(header)
    print("-" * len(header))
    for step in est.steps:
        print(
            f"{step.multiplication_count:5d} "
            f"{format_log2(step.coefficient_variance):>14} "
            f"{format_log2(step.digit_value_variance):>14} "
            f"{step.margin_bits:7.2f} "
            f"{_fmt_prob(step.log2_failure):>13}  "
            + (f"{_fmt_prob(step.union_log2_failure):>12}  "
               if args.paper_ss2clpx else "")
            + step.status
        )
    if switch_est is not None and args.paper_ss2clpx:
        support_label = "supported post-switch multiplications"
    elif switch_est is not None:
        support_label = "supported bounded-screen multiplications"
    else:
        support_label = "supported multiplications"
    print(f"  {support_label}:  {est.supported_multiplications}")


def main() -> int:
    args = parse_args()
    resolve_switch_args(args)
    print("CLPX scheme-switch noise estimate")
    print("  source: TFHEpp/include/clpx/bfv-clpx.hpp operation sequence")
    print("  note: PBS output noise is estimated separately from semantic input margins")
    effective_batch_size = args.batch_size or (args.numdigit - 1) * args.basebit
    print(
        f"  validbit={args.validbit} num_multi={args.num_multi} "
        f"shift={args.effective_shift} shiftnum={args.effective_shiftnum} "
        f"w={args.effective_w or 'full'} "
        f"batch_size={effective_batch_size} numdigit={args.numdigit} basebit={args.basebit}"
    )
    if args.compare_reverse_options:
        print_reverse_option_comparison(args)
        return 0
    if args.direction == "pipeline":
        if args.num_multi != 4 or args.input_log2_var is not None:
            raise SystemExit("pipeline derives input noise and requires four LUT lanes")
        if args.batch_size not in (None, 16) or (
            args.numdigit, args.basebit, args.carry_mode
        ) not in ((9, 2, "legacy"), (5, 4, "single")):
            raise SystemExit("pipeline requires 16-bit blocks and matching carry mode")
        w = args.effective_w
        if not 1 <= args.validbit <= 64 or not 4 <= w <= 60:
            raise SystemExit("pipeline expects 1..64 operand bits and w in 4..60")
        if 4 * args.effective_shiftnum != w:
            raise SystemExit("pipeline requires w = 4 * shiftnum")
        est = estimate_switched_product(validbit=args.validbit, w=w, basebit=args.basebit)
        print(f"TFHEpp Gaussian screen: w={w} shiftnum={w//4} output bits={2*args.validbit}")
        print(f"  forward decisions: {_fmt_prob(est.forward_log2_failure)}")
        print(f"  multiplication per position: {_fmt_prob(est.product.log2_failure)}")
        print(f"  multiplication union: {_fmt_prob(est.product.union_log2_failure)}")
        print(f"  reverse decisions: {_fmt_prob(est.reverse.semantic_log2_failure)}")
        print(f"  final decryption: {_fmt_prob(est.reverse.log2_failure)}")
        print(f"  pipeline estimate: {_fmt_prob(est.pipeline_log2_failure)}")
        envelope = reverse_envelope(
            validbit=2 * args.validbit, basebit=args.basebit,
            input_variance=est.product.coefficient_variance,
        )
        print("Reverse only, assuming primitive sub-Gaussian tails including FFT error:")
        print(f"  events={envelope.events} cutoff={envelope.cutoff:.4f} "
              f"limiting={envelope.limiting_decision}")
        print(f"  conditional union bound: {_fmt_prob(envelope.conditional_log2_failure)}")
        return 0
    if args.direction == "all":
        args.direction = "both"
        run_multiplication = True
    else:
        run_multiplication = args.direction in {"multiplication", "switched-multiplication"}
    if args.input_log2_var is not None and args.direction == "both":
        raise SystemExit("--input-log2-var requires a single --direction")

    if args.direction in {"both", "tlwes-to-clpx"}:
        print_tlwes_to_clpx(args)
    if args.direction == "both":
        print()
    if args.direction in {"both", "clpx-to-tlwes"}:
        print_clpx_to_tlwes(args)
    if run_multiplication:
        if args.direction == "both":
            print()
        print_multiplication(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
