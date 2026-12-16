#!/usr/bin/env python3
"""Noise estimates for TFHEpp's CLPX scheme-switching helpers.

The estimates compose the existing TFHE noise formulas in keyvariation.py along
the operation sequences implemented in TFHEpp/include/clpx/bfv-clpx.hpp.
These Gaussian screens assume additive independent errors. The ramp pair
propagates address error modulo 1/16 or 1/20 for paired extraction. Subsequent discrete tables refresh
noise conditional on correct decisions. No FFT error certificate is implied.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

from scipy.special import erfcx

try:
    from python.noiseestimation.keyvariation import (  # noqa: E402
        annihilatecalc,
        brnoisecalc,
        extpnoisecalc,
        iksnoisecalc,
    )
    from python.noiseestimation.params import clpx as default_params  # noqa: E402
except ModuleNotFoundError as exc:
    if exc.name != "python":
        raise
    from noiseestimation.keyvariation import (  # type: ignore[no-redef] # noqa: E402
        annihilatecalc,
        brnoisecalc,
        extpnoisecalc,
        iksnoisecalc,
    )
    from noiseestimation.params import clpx as default_params  # type: ignore[no-redef] # noqa: E402


NEG_INF = float("-inf")


@dataclass(frozen=True)
class TLWES2CLPXEstimate:
    input_variance: float
    iks_variance: float
    pbs_variance: float
    approximation_variance: float
    max_packed_input_variance: float
    packed_variance: float
    clpx_value_variance: float
    temp_tlwe_count: int
    max_terms_per_temp: int
    log2_failure: float


@dataclass(frozen=True)
class CLPX2TLWESEstimate:
    input_variance: float
    pbs02_variance: float
    pbs01_variance: float
    sumpra_variance: float
    max_homdecomp_sum_variance: float
    max_internal_pbs_input_variance: float
    max_final_pbs_input_variance: float
    rounded_digit_margin_bits: float
    homdecomp_margin_bits: float
    final_extraction_margin_bits: float
    carry_margin_bits: float
    output_variance: float
    produced_tlwes: int
    fid_round_pbs_count: int
    homdecomp_pbs_count: int
    bit_extraction_pbs_count: int
    carry_pbs_count: int
    total_pbs_count: int
    semantic_log2_failure: float
    log2_failure: float


@dataclass(frozen=True)
class CLPXMultiplicationStep:
    multiplication_count: int
    coefficient_variance: float
    digit_value_variance: float
    margin_bits: float
    log2_failure: float
    status: str
    union_log2_failure: float | None = None


@dataclass(frozen=True)
class CLPXMultiplicationEstimate:
    initial_coefficient_variance: float
    initial_digit_value_variance: float
    relin_coefficient_variance: float
    fft_round_coefficient_variance: float
    message_bound: float
    chain: str
    d: float
    steps: list[CLPXMultiplicationStep]
    supported_multiplications: int


@dataclass(frozen=True)
class HomDecompEstimate:
    sums: list[float]
    max_mid_to_low_input_variance: float
    max_sub_pbs_input_variance: float


def q_bits(P) -> int:
    return int(P.q).bit_length() - 1


def log2_variance(variance: float) -> float:
    if variance <= 0:
        return NEG_INF
    return math.log2(float(variance))


def format_log2(variance: float) -> str:
    value = log2_variance(variance)
    if value == NEG_INF:
        return "-inf"
    return f"{value:.2f}"


def _failure_log2(threshold: float, variance: float, count: int = 1) -> float:
    if variance <= 0:
        return NEG_INF
    if threshold <= 0:
        return 0.0
    # erfc underflows for precisely the small failure probabilities for which
    # this estimator is useful.  erfc(x) = exp(-x^2) * erfcx(x) keeps the
    # calculation in the log domain.
    x = threshold / math.sqrt(2.0 * variance)
    log_probability = math.log(float(erfcx(x))) - x * x + math.log(count)
    return min(0.0, log_probability / math.log(2.0))


def _union_log2(log_probabilities: list[float]) -> float:
    finite = [value for value in log_probabilities if value != NEG_INF]
    if not finite:
        return NEG_INF
    largest = max(finite)
    if largest >= 0:
        return 0.0
    total = sum(2.0 ** (value - largest) for value in finite)
    return min(0.0, largest + math.log2(total))


def _margin_failure_log2(margin_bits: float, count: int) -> float:
    if count <= 0 or math.isinf(margin_bits):
        return NEG_INF
    return _failure_log2(2.0 ** (margin_bits / 2.0), 1.0, count)


def tlwe_failure_log2(P, variance: float, count: int = 1) -> float:
    threshold = P.q / (2.0 * P.plain_modulus)
    return _failure_log2(threshold, variance, count)


def clpx_digit_failure_log2(P, coefficient_variance: float, count: int = 1) -> tuple[float, float]:
    value_variance = (1.0 + float(P.plain_modulus) ** 2) * coefficient_variance
    threshold = P.q / 4.0
    return value_variance, _failure_log2(threshold, value_variance, count)


def clpx_value_margin_log2(P, value_variance: float, d: float = 6.0) -> float:
    if value_variance <= 0:
        return float("inf")
    threshold_log2 = 2.0 * math.log2(P.q / 4.0) - 1.0 - 2.0 * math.log2(d)
    return threshold_log2 - math.log2(value_variance)


def pbs_input_margin_log2(
    brP,
    input_variance: float,
    num_out: int = 1,
    input_plain_modulus: int | None = None,
) -> float:
    """Variance-bit margin including ManyLUT address quantization."""
    input_variance += address_variance(brP, num_out)
    plain_modulus = int(
        brP.domainP.plain_modulus
        if input_plain_modulus is None
        else input_plain_modulus
    )
    # The forward switch uses signed Boolean phases +/-1/8. Its
    # nearest sign boundary is at zero, a full 1/8 away.
    distance = float(brP.domainP.q) / plain_modulus
    return 2.0 * math.log2(distance) - math.log2(input_variance)


def decision_margin_log2(threshold: float, variance: float) -> float:
    """Return log2(threshold^2 / variance) for a custom PBS decision."""
    if variance <= 0:
        return float("inf")
    if threshold <= 0:
        return NEG_INF
    return 2.0 * math.log2(threshold) - math.log2(variance)


def scale_variance_between(variance: float, domainP, targetP) -> float:
    if variance <= 0:
        return 0.0
    shift = q_bits(targetP) - q_bits(domainP)
    return math.ldexp(float(variance), 2 * shift)


def shift_variance(variance: float, bits: int) -> float:
    if variance <= 0:
        return 0.0
    return math.ldexp(float(variance), 2 * bits)


def identity_key_switch_variance(ksP, input_variance: float = 0.0) -> float:
    propagated = scale_variance_between(input_variance, ksP.domainP, ksP.targetP)
    return propagated + float(iksnoisecalc(ksP))


def pbs_variance(brP) -> float:
    return float(brnoisecalc(brP))


def address_variance(brP, num_out: int = 1) -> float:
    """BRModSwitch variance in input-modulus units for TFHEpp binary keys.

    Subtracting half the mask rounding residual centers the binary secret.
    The body contributes one more independent rounding error. ManyLUT
    rounds to a multiple of the next power of two at least as large as the lane count.
    """
    if num_out < 1:
        raise ValueError("num_out must be positive")
    low = brP.domainP
    lanes = 1 << (num_out - 1).bit_length()
    step = low.q * lanes / (2 * brP.targetP.n)
    second = low.variance_key_coefficient + (low.expectation_key_coefficient - 0.5)**2
    return (1 + low.n * low.k * second) * step**2 / 12


def _screen_pbs_variance(br, output_rms):
    """Use the larger of modeled variance and measured total mean square.

    RMS is in normalized torus units, measured about the output at the
    actual rounded address. It already includes the row and FFT errors.
    """
    modeled = pbs_variance(br)
    if output_rms is None:
        return modeled
    if not math.isfinite(output_rms) or not 0 < output_rms <= 0.5:
        raise ValueError("expected normalized PBS output RMS in (0, 1/2]")
    return max(modeled, (output_rms * br.targetP.q)**2)


def digit_radius(digit: int, basebit: int) -> float:
    """Minimum normalized distance before a HomDecomp sign lookup.

    The block encodes (Z+1/4)/2^(block+4). The first subtraction cancels
    the guard exactly. Later subtractions remove 1/4 or 3/4 of a digit
    according to the preceding half, leaving at most a quarter-digit
    deviation. The guard supplies the extra 1/(4 H^digit) of slack.
    """
    if digit < 0 or basebit not in (2, 4):
        raise ValueError("expected a nonnegative index and two- or four-bit digits")
    H = 1 << basebit
    if digit == 0:
        return 0.25 - 0.5 / H
    if digit == 1:
        return 0.5 / H
    return 0.25 / H + 0.25 / H**digit


def reverse_lvl2_pbs_variance(
    bgbit: int,
    *,
    levels: int = 4,
    domainP=default_params.lvlhalfparam,
    targetP=default_params.lvl2param,
) -> float:
    """Evaluate a reverse-switch lvl2 PBS gadget decomposition candidate."""
    if bgbit <= 0 or levels <= 0:
        raise ValueError("bgbit and levels must be positive")
    base = 1 << bgbit
    candidate_target = type(
        f"ReverseLvl2_l{levels}_b{bgbit}",
        (targetP,),
        {
            "l": levels,
            "la": levels,
            "Bbit": bgbit,
            "Babit": bgbit,
            "B": base,
            "Ba": base,
        },
    )
    candidate_bk = type(
        f"ReverseLvlh2_l{levels}_b{bgbit}",
        (),
        {"domainP": domainP, "targetP": candidate_target},
    )
    return pbs_variance(candidate_bk)


def _key_square_coefficient_variance(P) -> float:
    second_moment = P.variance_key_coefficient + P.expectation_key_coefficient**2
    return float(P.n * second_moment * second_moment)


def clpx_relinearization_variance(P=default_params.lvl2param) -> float:
    """Approximate coefficient variance added by CLPX Relinearization().

    CLPXMult relinearizes the c2 term through the standard TFHEpp
    relinKeySwitch path.  This treats that operation as an external product
    with a HalfTRGSW encryption of s^2.  It is a screening model, not a sampled
    validation of FFT/rescale error.
    """
    return float(
        extpnoisecalc(
            P,
            P.σ,
            0.0,
            0.0,
            _key_square_coefficient_variance(P),
        )
    )


def hom_decomp_variances(
    input_variance: float,
    *,
    high2midP=default_params.lvl21param,
    mid2lowP=default_params.lvl1hparam,
    brP=default_params.lvlh1param,
    basebit: int = 2,
    numdigit: int = 6,
    source_bits: int | None = None,
) -> HomDecompEstimate:
    domain_bits = q_bits(high2midP.domainP)
    if source_bits is None:
        source_bits = domain_bits
    if source_bits < basebit * numdigit or source_bits > domain_bits:
        raise ValueError("invalid HomDecomp source window")
    subtlwe_variance = 0.0
    sums: list[float] = []
    max_mid_input = 0.0
    max_pbs_input = 0.0

    for digit in range(1, numdigit + 1):
        shifted_input = shift_variance(input_variance, source_bits - basebit * digit)
        cres = identity_key_switch_variance(high2midP, shifted_input)
        if digit != 1:
            cres += subtlwe_variance
        sums.append(cres)

        max_mid_input = max(max_mid_input, cres)
        tlwelvlhalf = identity_key_switch_variance(mid2lowP, cres)
        if digit != numdigit:
            max_pbs_input = max(max_pbs_input, tlwelvlhalf)
            subtlwe_variance = pbs_variance(brP)

    return HomDecompEstimate(
        sums=sums,
        max_mid_to_low_input_variance=max_mid_input,
        max_sub_pbs_input_variance=max_pbs_input,
    )


def estimate_tlwes_to_clpx(
    *,
    validbit: int = 8,
    num_multi: int = 4,
    shift: int = 0,
    w: int | None = None,
    iksP=default_params.lvl10param,
    bkP=default_params.lvl02param,
    sskP=default_params.lvl22param,
    input_variance: float | None = None,
    rotationP=None,
    output_rms: float | None = None,
) -> TLWES2CLPXEstimate:
    if validbit <= 0:
        raise ValueError("validbit must be positive")
    if num_multi <= 0:
        raise ValueError("num_multi must be positive")
    if shift < 0:
        raise ValueError("shift must be non-negative")
    if sskP.domainP is not bkP.targetP:
        raise ValueError("sskP.domainP must match bkP.targetP")

    input_var = float(iksP.domainP.σ if input_variance is None else input_variance)
    iks_var = identity_key_switch_variance(iksP, input_var)
    # The shared key changes only the blind rotation. The annihilation
    # key, truncation scale, and product still use the original CLPX ring.
    if rotationP is None:
        rotationP = bkP
    if (rotationP.domainP is not bkP.domainP or
            any(getattr(rotationP.targetP, attr) != getattr(bkP.targetP, attr)
                for attr in ("n", "q", "k"))):
        raise ValueError("rotation key must use the same input and output dimensions")
    pbs_var = _screen_pbs_variance(rotationP, output_rms)

    target_bits = q_bits(bkP.targetP)
    truncation_bits = target_bits if w is None else int(w)
    if truncation_bits <= 0:
        raise ValueError("w must be positive")
    if truncation_bits > target_bits:
        raise ValueError("w cannot exceed the target torus bit width")

    temp_count = validbit + truncation_bits - 1
    temp_vars = [0.0 for _ in range(temp_count)]
    term_counts = [0 for _ in range(temp_count)]
    step = num_multi * (shift + 1)

    for input_index in range(validbit):
        for j in range(truncation_bits - 1, -1, -step):
            for lane in range(num_multi):
                for small_shift in range(shift + 1):
                    bit_index = j - lane * (shift + 1) - small_shift
                    if 0 <= bit_index < truncation_bits:
                        out_index = input_index + bit_index
                        temp_vars[out_index] += shift_variance(pbs_var, small_shift)
                        term_counts[out_index] += 1

    max_temp = max(temp_vars) if temp_vars else 0.0
    # TFHEpp uses Q=q/2 for the binary CLPX encoder. The omitted
    # geometric tail is at most Q*2^-w. Treat its square as a variance
    # proxy, consistently with the paper's multiplication model.
    scale = bkP.targetP.q / 2 if bkP.targetP.plain_modulus == 2 else bkP.targetP.q
    approximation_var = math.ldexp(scale**2, -2 * truncation_bits)
    packed_var = float(
        annihilatecalc(bkP.targetP, max_temp + approximation_var)
    )
    value_var, log2_fail = clpx_digit_failure_log2(
        bkP.targetP, packed_var, count=validbit
    )
    return TLWES2CLPXEstimate(
        input_variance=input_var,
        iks_variance=iks_var,
        pbs_variance=pbs_var,
        approximation_variance=approximation_var,
        max_packed_input_variance=max_temp,
        packed_variance=packed_var,
        clpx_value_variance=value_var,
        temp_tlwe_count=temp_count,
        max_terms_per_temp=max(term_counts) if term_counts else 0,
        log2_failure=log2_fail,
    )


def estimate_clpx_to_tlwes(
    *,
    validbit: int = 8,
    batch_size: int | None = None,
    numdigit: int = 9,
    basebit: int = 2,
    carry_mode: str = "legacy",
    iksP10=default_params.lvl1hparam,
    iksP21=default_params.lvl21param,
    bkP01=default_params.lvlh1param,
    bkP02=default_params.lvlh2param,
    iksP20=default_params.lvl2hparam,
    input_variance: float | None = None,
) -> CLPX2TLWESEstimate:
    if validbit <= 0:
        raise ValueError("validbit must be positive")
    if numdigit < 2:
        raise ValueError("numdigit must be at least 2")
    if basebit <= 0:
        raise ValueError("basebit must be positive")
    if carry_mode not in {"legacy", "single"}:
        raise ValueError("carry_mode must be 'legacy' or 'single'")
    if carry_mode == "legacy" and basebit != 2:
        raise ValueError("the legacy two-digit carry is modeled only for basebit=2")
    if carry_mode == "single" and basebit != 4:
        raise ValueError("the single-PBS carry requires basebit = 4")
    implementation_block_size = (numdigit - 1) * basebit
    if batch_size is None:
        batch_size = implementation_block_size
    elif batch_size != implementation_block_size:
        raise ValueError(
            "batch_size must equal (numdigit - 1) * basebit to match TFHEpp"
        )

    input_var = float(iksP20.domainP.σ if input_variance is None else input_variance)
    pbs02_var = pbs_variance(bkP02)
    pbs01_var = pbs_variance(bkP01)
    max_final_input = 0.0
    max_sum_var = 0.0
    rounded_margin = float("inf")
    hom_margin = float("inf")
    final_margin = float("inf")
    carry_margin = float("inf")
    output_vars: list[float] = []
    fid_round_pbs_count = 0
    homdecomp_pbs_count = 0
    bit_extraction_pbs_count = 0
    carry_pbs_count = 0

    remaining = validbit
    epoch_count = (validbit + batch_size - 1) // batch_size
    sumpra_var = 0.0
    previous_scaled_var = 0.0
    addr2 = address_variance(bkP02)
    addr1 = address_variance(bkP01)
    low_q = iksP10.targetP.q

    # The same input variance applies to each coefficient. The first
    # ramp has unit slope up to sign, the second divides by eight.
    first = identity_key_switch_variance(iksP20, input_var) + addr2
    fid_stage1 = pbs02_var + scale_variance_between(
        first, bkP02.domainP, bkP02.targetP
    )
    second = identity_key_switch_variance(iksP20, fid_stage1) + addr2
    fid_stage2 = pbs02_var + scale_variance_between(
        second, bkP02.domainP, bkP02.targetP
    ) / 64.0
    max_internal_input = max(first, second)

    for epoch in range(epoch_count):
        current_batch = min(batch_size, remaining)
        for _ in range(current_batch):
            x_minus_b = previous_scaled_var + 4.0 * fid_stage2
            rounded_input = identity_key_switch_variance(iksP20, x_minus_b) + addr2
            max_internal_input = max(max_internal_input, rounded_input)
            rounded_threshold = float(iksP20.targetP.q) / 32.0
            rounded_margin = min(
                rounded_margin,
                decision_margin_log2(rounded_threshold, rounded_input),
            )

            # The combined rounded-digit/weight LUT replaces the previous
            # three-PBS chain with one refreshed lvl2 ciphertext.
            sumpra_var += pbs02_var
            previous_scaled_var = fid_stage2
            fid_round_pbs_count += 3

        carry_digits = 2 if carry_mode == "legacy" else 1
        hom_numdigit = numdigit + carry_digits
        hom = hom_decomp_variances(
            sumpra_var,
            high2midP=iksP21,
            mid2lowP=iksP10,
            brP=bkP01,
            basebit=basebit,
            numdigit=hom_numdigit,
            source_bits=basebit * hom_numdigit,
        )
        homdecomp_pbs_count += hom_numdigit - 1
        max_sum_var = max(max_sum_var, max(hom.sums))
        for digit, variance in enumerate(hom.sums[:-1]):
            value = identity_key_switch_variance(iksP10, variance) + addr1
            max_internal_input = max(max_internal_input, value)
            hom_margin = min(hom_margin, decision_margin_log2(
                low_q * digit_radius(digit, basebit), value
            ))

        for digit in range(1, numdigit):
            temp = identity_key_switch_variance(iksP10, hom.sums[digit])
            active_bits = min(
                basebit,
                max(0, current_batch - (digit - 1) * basebit),
            )
            if active_bits == 0:
                continue

            for k in range(active_bits):
                shift = basebit - k - 1
                # Address rounding happens after the bit shift.
                final_input = shift_variance(temp, shift) + addr1
                threshold = low_q * digit_radius(digit, basebit) * (1 << shift)
                max_final_input = max(max_final_input, final_input)
                final_margin = min(
                    final_margin,
                    decision_margin_log2(threshold, final_input),
                )
                output_vars.append(pbs01_var)
            bit_extraction_pbs_count += active_bits

        remaining -= current_batch
        if epoch < epoch_count - 1:
            if carry_mode == "legacy":
                carry_inputs = [
                    identity_key_switch_variance(iksP10, hom.sums[numdigit + i])
                    for i in range(2)
                ]
                carry_checks = (
                    (numdigit, 1, carry_inputs[0]),
                    (numdigit + 1, 1, carry_inputs[1]),
                    (numdigit, 2, 4 * carry_inputs[0]),
                )
                for digit, factor, variance in carry_checks:
                    carry_input = variance + addr2
                    max_internal_input = max(max_internal_input, carry_input)
                    threshold = low_q * digit_radius(digit, basebit) * factor
                    carry_margin = min(carry_margin, decision_margin_log2(
                        threshold, carry_input
                    ))
                sumpra_var = 3.0 * pbs02_var
                carry_pbs_count += 3
            else:
                carry_input = identity_key_switch_variance(
                    iksP10, hom.sums[numdigit]
                )
                carry_input += addr2
                max_internal_input = max(max_internal_input, carry_input)
                carry_threshold = low_q * digit_radius(numdigit, basebit)
                carry_margin = min(
                    carry_margin,
                    decision_margin_log2(carry_threshold, carry_input),
                )
                sumpra_var = pbs02_var
                carry_pbs_count += 1

    output_var = max(output_vars) if output_vars else 0.0
    # clpx/bfv-clpx.hpp emits signed Boolean phases +/-1/8. The
    # generic integer TLWE decoder has a different half-step.
    log2_fail = _failure_log2(bkP01.targetP.q / 8, output_var, count=len(output_vars))
    total_pbs_count = (
        fid_round_pbs_count
        + homdecomp_pbs_count
        + bit_extraction_pbs_count
        + carry_pbs_count
    )
    semantic_log2_failure = _union_log2(
        [
            _margin_failure_log2(rounded_margin, fid_round_pbs_count // 3),
            _margin_failure_log2(hom_margin, homdecomp_pbs_count),
            _margin_failure_log2(final_margin, len(output_vars)),
            _margin_failure_log2(carry_margin, carry_pbs_count),
        ]
    )
    return CLPX2TLWESEstimate(
        input_variance=input_var,
        pbs02_variance=pbs02_var,
        pbs01_variance=pbs01_var,
        sumpra_variance=sumpra_var,
        max_homdecomp_sum_variance=max_sum_var,
        max_internal_pbs_input_variance=max_internal_input,
        max_final_pbs_input_variance=max_final_input,
        rounded_digit_margin_bits=rounded_margin,
        homdecomp_margin_bits=hom_margin,
        final_extraction_margin_bits=final_margin,
        carry_margin_bits=carry_margin,
        output_variance=output_var,
        produced_tlwes=len(output_vars),
        fid_round_pbs_count=fid_round_pbs_count,
        homdecomp_pbs_count=homdecomp_pbs_count,
        bit_extraction_pbs_count=bit_extraction_pbs_count,
        carry_pbs_count=carry_pbs_count,
        total_pbs_count=total_pbs_count,
        semantic_log2_failure=semantic_log2_failure,
        log2_failure=log2_fail,
    )


def clpx_multiply_value_variance(
    lhs_value_variance: float,
    rhs_value_variance: float,
    *,
    P=default_params.lvl2param,
    message_bound: float | None = None,
    relin_coefficient_variance: float | None = None,
    fft_round_coefficient_variance: float = 1.0 / 12.0,
) -> float:
    """Approximate digit-value variance after one CLPXMult.

    The plaintext digit values of both operands are assumed bounded in absolute
    value by `message_bound`.  TFHEpp's CLPX multiplication rescales by
    `P::plain_modulus`, so the first-order message-noise terms are divided by
    that value squared.  The caller must choose a bound matching the application
    semantics; growing integer products are not modeled automatically.
    """
    if message_bound is None:
        message_bound = float(P.plain_modulus - 1)
    if relin_coefficient_variance is None:
        relin_coefficient_variance = clpx_relinearization_variance(P)

    plain = float(P.plain_modulus)
    # clpxSymIntDecrypt divides the digit-value expression by q/2.  Do the
    # multiplication recurrence in normalized digit units, then scale back to
    # torus-value units for reporting and failure estimates.
    norm_scale = (P.q / 2.0) ** 2
    lhs_normalized = lhs_value_variance / norm_scale
    rhs_normalized = rhs_value_variance / norm_scale
    message_term = (
        message_bound * message_bound * (lhs_normalized + rhs_normalized)
        + lhs_normalized * rhs_normalized
    ) / (plain * plain)
    coefficient_to_value = 1.0 + plain * plain
    relin_term = coefficient_to_value * (
        relin_coefficient_variance + fft_round_coefficient_variance
    ) / norm_scale
    return (message_term + relin_term) * norm_scale


def paper_clpx_multiplication_variance(
    lhs_coefficient_variance: float,
    rhs_coefficient_variance: float,
    lhs_nonzero_terms: int,
    rhs_nonzero_terms: int,
    *,
    P=default_params.SS2CLPXlvl2param,
) -> float:
    """Nagai et al. coefficient variance for CLPX multiplication."""
    b = float(P.plain_modulus)
    common = 6.0 * P.n + math.sqrt(3.0 * P.n)
    lhs_factor = ((b + 1.0) * lhs_nonzero_terms + common) ** 2
    rhs_factor = ((b + 1.0) * rhs_nonzero_terms + common) ** 2
    return (
        lhs_factor * rhs_coefficient_variance
        + rhs_factor * lhs_coefficient_variance
    )


def paper_clpx_fixed_noise_threshold(
    *,
    P=default_params.SS2CLPXlvl2param,
    relinearization_base: int | None = None,
) -> float:
    """Fixed noise allowances for the TFHEpp signed decoder.

    The paper's ``w_rlin`` is the integer base used to decompose the
    relinearized polynomial, not the unrelated Delta_b truncation width ``w``.
    TFHEpp has ``P.l`` gadget rows whose signed digits use base ``P.B``.
    """
    b = float(P.plain_modulus)
    w_rlin = int(P.B if relinearization_base is None else relinearization_base)
    if w_rlin <= 0:
        raise ValueError("relinearization_base must be positive")
    a1 = (b + 1.0) * math.sqrt(3.0 * P.n) * (
        1.0 + 2.0 * math.sqrt(3.0 * P.n) + 12.0 * P.n
    )
    a2 = (
        6.0
        * math.sqrt(3.0)
        * (b + 1.0)
        * P.n
        * P.alpha
        * P.l
        * w_rlin
    )
    # clpxSymIntDecrypt divides (X-b)*phase by q/2 and rounds to
    # the nearest integer. In raw torus units the half-step is q/4.
    return P.q / 4.0 - a1 - a2


def estimate_clpx_multiplication_depth(
    *,
    initial_coefficient_variance: float | None = None,
    validbit: int = 8,
    num_multi: int = 4,
    shift: int = 0,
    w: int | None = None,
    max_multiplications: int = 16,
    chain: str = "fresh",
    P=default_params.lvl2param,
    iksP=default_params.lvl10param,
    bkP=default_params.lvl02param,
    sskP=default_params.lvl22param,
    message_bound: float | None = None,
    d: float = 6.0,
    model: str = "tfhepp",
) -> CLPXMultiplicationEstimate:
    if validbit <= 0:
        raise ValueError("validbit must be positive")
    if max_multiplications < 0:
        raise ValueError("max_multiplications must be non-negative")
    if chain not in {"fresh", "square"}:
        raise ValueError("chain must be 'fresh' or 'square'")
    if d <= 0:
        raise ValueError("d must be positive")
    if model not in {"tfhepp", "paper"}:
        raise ValueError("model must be 'tfhepp' or 'paper'")

    if initial_coefficient_variance is None:
        initial_coefficient_variance = estimate_tlwes_to_clpx(
            validbit=validbit,
            num_multi=num_multi,
            shift=shift,
            w=w,
            iksP=iksP,
            bkP=bkP,
            sskP=sskP,
        ).packed_variance
    if message_bound is None:
        message_bound = float(P.plain_modulus - 1)

    relin_var = clpx_relinearization_variance(P)
    fft_round_var = 1.0 / 12.0
    coeff_to_value = 1.0 + float(P.plain_modulus) ** 2
    initial_value_var = coeff_to_value * initial_coefficient_variance

    if model == "paper":
        threshold = paper_clpx_fixed_noise_threshold(P=P)
        current_coeff_var = initial_coefficient_variance
        fresh_coeff_var = initial_coefficient_variance
        current_nonzero_terms = validbit
        fresh_nonzero_terms = validbit
        steps: list[CLPXMultiplicationStep] = []
        supported = 0
        for count in range(0, max_multiplications + 1):
            output_variance = (
                (float(P.plain_modulus) + 1.0) ** 2 * current_coeff_var
            )
            margin = (
                2.0 * math.log2(threshold) - math.log2(output_variance)
                if threshold > 0 and output_variance > 0
                else float("-inf")
            )
            log2_fail = (
                _failure_log2(threshold, output_variance, count=1)
                if threshold > 0
                else 0.0
            )
            # For one switched multiplication this counts 2*validbit
            # output positions. It excludes forward and reverse errors.
            union_fail = _failure_log2(
                threshold, output_variance, count=current_nonzero_terms
            )
            status = "OK" if union_fail <= -64.0 else "FAIL"
            if status == "OK":
                supported = count
            steps.append(
                CLPXMultiplicationStep(
                    multiplication_count=count,
                    coefficient_variance=current_coeff_var,
                    digit_value_variance=output_variance,
                    margin_bits=margin,
                    log2_failure=log2_fail,
                    status=status,
                    union_log2_failure=union_fail,
                )
            )
            if count == max_multiplications:
                break
            rhs_coeff_var = (
                fresh_coeff_var if chain == "fresh" else current_coeff_var
            )
            rhs_nonzero_terms = (
                fresh_nonzero_terms if chain == "fresh" else current_nonzero_terms
            )
            current_coeff_var = paper_clpx_multiplication_variance(
                current_coeff_var,
                rhs_coeff_var,
                current_nonzero_terms,
                rhs_nonzero_terms,
                P=P,
            )
            current_nonzero_terms += rhs_nonzero_terms

        return CLPXMultiplicationEstimate(
            initial_coefficient_variance=initial_coefficient_variance,
            initial_digit_value_variance=(
                (float(P.plain_modulus) + 1.0) ** 2
                * initial_coefficient_variance
            ),
            relin_coefficient_variance=relin_var,
            fft_round_coefficient_variance=fft_round_var,
            message_bound=message_bound,
            chain=chain,
            d=d,
            steps=steps,
            supported_multiplications=supported,
        )

    current_value_var = initial_value_var
    fresh_value_var = initial_value_var
    steps: list[CLPXMultiplicationStep] = []
    supported = 0

    for count in range(0, max_multiplications + 1):
        coeff_var = current_value_var / coeff_to_value
        margin = clpx_value_margin_log2(P, current_value_var, d)
        log2_fail = _failure_log2(P.q / 4.0, current_value_var, count=1)
        status = "OK" if margin >= 0 else "FAIL"
        if status == "OK":
            supported = count
        steps.append(
            CLPXMultiplicationStep(
                multiplication_count=count,
                coefficient_variance=coeff_var,
                digit_value_variance=current_value_var,
                margin_bits=margin,
                log2_failure=log2_fail,
                status=status,
            )
        )
        if count == max_multiplications:
            break
        rhs = fresh_value_var if chain == "fresh" else current_value_var
        current_value_var = clpx_multiply_value_variance(
            current_value_var,
            rhs,
            P=P,
            message_bound=message_bound,
            relin_coefficient_variance=relin_var,
            fft_round_coefficient_variance=fft_round_var,
        )

    return CLPXMultiplicationEstimate(
        initial_coefficient_variance=initial_coefficient_variance,
        initial_digit_value_variance=initial_value_var,
        relin_coefficient_variance=relin_var,
        fft_round_coefficient_variance=fft_round_var,
        message_bound=message_bound,
        chain=chain,
        d=d,
        steps=steps,
        supported_multiplications=supported,
    )

@dataclass(frozen=True)
class SwitchedProductEstimate:
    product: CLPXMultiplicationStep
    reverse: CLPX2TLWESEstimate
    forward_log2_failure: float
    pipeline_log2_failure: float


def _forward_product(validbit, w, lanes=4, shared=False, forward_rms=None):
    if validbit < 1 or validbit > 64:
        raise ValueError("expected 1 to 64 operand bits")
    if lanes not in (4, 8) or w < lanes or w > 60 or w % lanes:
        raise ValueError("expected 4 or 8 lanes and a positive multiple of lanes up to 60")
    P = default_params
    forward = dict(
        validbit=validbit, w=w, num_multi=lanes, shift=w // lanes - 1,
        iksP=P.lvl1hparam, bkP=P.SS2CLPXlvlh2param, sskP=P.SS2CLPXlvl22param,
    )
    rotation = P.CLPX2TFHElvlh2param if shared else P.SS2CLPXlvlh2param
    packed = estimate_tlwes_to_clpx(**forward, rotationP=rotation,
                                    output_rms=forward_rms)
    margin = pbs_input_margin_log2(
        rotation, packed.iks_variance, num_out=lanes,
        input_plain_modulus=P.lvl1param.plain_modulus,
    )
    forward_fail = _margin_failure_log2(margin, 2 * validbit)
    product = estimate_clpx_multiplication_depth(
        initial_coefficient_variance=packed.packed_variance,
        max_multiplications=1, P=P.SS2CLPXlvl2param, model="paper", **forward,
    ).steps[1]
    return product, forward_fail, packed.packed_variance


def estimate_switched_product(*, validbit: int, w: int, basebit: int) -> SwitchedProductEstimate:
    """One full-width TFHEpp product, with four forward lanes and one PBS/bit.

    Gaussian screening only. The same product noise enters both the
    multiplication and reverse decisions. A union sum can overcount
    these events and needs no independence between the decisions.
    """
    if basebit not in (2, 4):
        raise ValueError("TFHEpp supports two- or four-bit digits")
    P = default_params
    product, forward_fail, _ = _forward_product(validbit, w)
    reverse = estimate_clpx_to_tlwes(
        validbit=2 * validbit, numdigit=1 + 16 // basebit, basebit=basebit,
        carry_mode="single" if basebit == 4 else "legacy",
        bkP02=P.CLPX2TFHElvlh2param, input_variance=product.coefficient_variance,
    )
    total = _union_log2([
        forward_fail, product.union_log2_failure,
        reverse.semantic_log2_failure, reverse.log2_failure,
    ])
    return SwitchedProductEstimate(product, reverse, forward_fail, total)


@dataclass(frozen=True)
class ReverseEnvelope:
    events: int
    cutoff: float
    limiting_decision: str
    conditional_log2_failure: float


def reverse_envelope(*, validbit: int, basebit: int, input_variance: float,
                     products: int = 1, paired: bool = False,
                     reverse_rms: float | None = None,
                     input_bias: float = 0.0) -> ReverseEnvelope:
    """Conditional error budget for the 16-bit block implementation.

    Assume each primitive error is bounded by t times its normalized RMS
    plus one quantization unit except with probability 2 exp(-t^2/2).
    Input variance and the normalized deterministic input_bias must
    cover all error around the valid CLPX residues.
    This assumption, including FFT error, is not proved by the variance
    estimator. No independence between events is used in the union bound.
    """
    limit = default_params.SS2CLPXlvl2param.n if paired else 128
    if validbit < 1 or validbit > limit or basebit not in (2, 4) or products < 1:
        raise ValueError(f"expected 1..{limit} output bits, 2/4-bit digits and positive products")
    if not math.isfinite(input_bias) or input_bias < 0:
        raise ValueError("normalized input bias must be finite and nonnegative")
    if not math.isfinite(input_variance) or input_variance < 0:
        raise ValueError("input variance must be finite and nonnegative")
    P = default_params
    br1, br2 = P.lvlh1param, P.CLPX2TFHElvlh2param
    q1, q2 = br1.targetP.q, br2.targetP.q
    qh = br1.domainP.q
    data, carry = 16 // basebit, 4 // basebit
    digits = 1 + data + carry
    blocks = (validbit + 15) // 16
    transfers = 3 if basebit == 2 else 1
    # Count all executed primitives, including unused high digits.
    lvl2 = 3 * validbit + transfers * (blocks - 1)
    lvl1 = (digits - 1) * blocks + validbit
    events = products * (
        validbit + 3 * validbit + 2 * lvl2 + 2 * lvl1
        + digits * blocks + (digits + data) * blocks + carry * (blocks - 1)
    )

    if paired:
        # Each endpoint has one input and three KS/address/output triples.
        # Bits and carry transfers each have two switches, address and output.
        events = products * (10 * ((validbit + 1) // 2) + 4 * (validbit + blocks - 1))

    # Each constraint is affine in t. Evaluate slope and bias independently.
    def constraints(bias):
        def primitive(variance, modulus):
            return (1 if bias else math.sqrt(variance)) / modulus

        k20 = primitive(iksnoisecalc(P.lvl2hparam), qh)
        k21 = primitive(iksnoisecalc(P.lvl21param), q1)
        k1h = primitive(iksnoisecalc(P.lvl1hparam), qh)
        r1 = primitive(address_variance(br1), qh)
        r2 = primitive(address_variance(br2), qh)
        b1 = primitive(pbs_variance(br1), q1)
        b2 = primitive(_screen_pbs_variance(br2, reverse_rms), q2)
        source = input_bias if bias else math.sqrt(input_variance) / q2
        if paired:
            lut = 0.5 / q2 if bias else 0
            ramp = (source + 2 * (k20 + r2) + b2) / 10 + b2 + lut
            yield "digit range and prefix", 5 * (ramp + b2), 1 / 20
            yield "rounding", 5 * ramp + k20 + r2, 1 / 40
            yield "decryption", (4 if blocks > 1 else 1) * b1, 1 / 8
            for block in range(blocks):
                width = min(16, validbit - 16 * block)
                accum = ((width + 1) // 2 + int(block > 0)) * b2
                for j in range(1, width + 1):
                    error = (1 << (20 - j)) * accum + k21 + k1h + r1
                    yield "bit", error + (b1 if j > 1 else 0), 1 / 8
                if block + 1 < blocks:
                    yield "carry", 2 * accum + k21 + b1 + k1h + r2, 1 / 32
            return
        ramp = (source + 2 * (k20 + r2) + b2) / 8 + b2
        yield "digit range", 3 * (ramp + b2), 1 / 32
        yield "rounding", (2 if validbit == 1 else 3) * ramp + k20 + r2, 1 / 32
        yield "decryption", b1, 1 / 8
        for block in range(blocks):
            width = min(16, validbit - 16 * block)
            accum = (width + (transfers if block else 0)) * b2
            for j in range(digits):
                shift = basebit * (digits - j - 1)
                error = (1 << shift) * accum + k21 + (b1 if j else 0) + k1h
                radius = digit_radius(j, basebit)
                if j < digits - 1:
                    yield "decomposition", error + r1, radius
                if 1 <= j <= data:
                    for k in range(min(basebit, width - (j - 1) * basebit)):
                        factor = 1 << (basebit - k - 1)
                        yield "extraction", factor * error + r1, factor * radius
                if block < blocks - 1 and j > data:
                    yield "carry", error + r2, radius
                    if basebit == 2 and j == data + 1:
                        yield "shifted carry", 2 * error + r2, 2 * radius

    limits = (
        ((radius - offset) / scale, name)
        for (name, scale, radius), (_, offset, _) in
        zip(constraints(False), constraints(True), strict=True)
    )
    maximum, limiting = min(limits)
    cutoff = 0.99 * max(0.0, maximum)
    log_failure = min(0.0, math.log2(2 * events) - cutoff**2 / (2 * math.log(2)))
    return ReverseEnvelope(events, cutoff, limiting, log_failure)


@dataclass(frozen=True)
class PairedProductEstimate:
    product: CLPXMultiplicationStep
    total_reverse_pbs: int
    forward_log2_failure: float
    rounding_log2_failure: float
    reverse_log2_failure: float
    pipeline_log2_failure: float
    envelope: ReverseEnvelope
    packed_variance: float


def estimate_paired_product(
    *, validbit: int, w: int, lanes: int = 4, shared: bool = False,
    forward_rms: float | None = None, reverse_rms: float | None = None,
) -> PairedProductEstimate:
    """Gaussian screen and separate conditional envelope for paired TFHEpp.

    The operand width is validbit. The reverse switch uses 16-bit blocks,
    direct Boolean extraction, and a single carry lookup at each boundary.
    Set lanes=8 and shared=True for the eight-lane shared-key implementation.
    Optional normalized lvl2 PBS output RMS values apply a measured floor
    in both the Gaussian and absolute-error calculations. Omitting them
    excludes FFT error. Neither calculation establishes tail probabilities.
    Variance addition is heuristic, especially across shared ramp endpoints.
    """
    product, forward, packed = _forward_product(validbit, w, lanes, shared, forward_rms)
    count, rounding, reverse, envelope = _paired_reverse(
        2 * validbit, product.coefficient_variance, reverse_rms
    )
    return PairedProductEstimate(
        product, count, forward, rounding, reverse,
        _union_log2([forward, product.union_log2_failure, reverse]), envelope, packed,
    )


def _paired_reverse(bits, variance_in, reverse_rms, bias=0.0):
    """Paired extraction, including an optional normalized source allowance."""
    endpoints = (bits + 1) // 2
    P = default_params
    br1, br2 = P.lvlh1param, P.CLPX2TFHElvlh2param
    q1, q2, qh = br1.targetP.q, br2.targetP.q, br1.domainP.q
    k20 = identity_key_switch_variance(P.lvl2hparam) / qh**2
    k21 = identity_key_switch_variance(P.lvl21param) / q1**2
    k1h = identity_key_switch_variance(P.lvl1hparam) / qh**2
    r1, r2 = (address_variance(br) / qh**2 for br in (br1, br2))
    u1 = pbs_variance(br1) / q1**2
    u2 = _screen_pbs_variance(br2, reverse_rms) / q2**2
    vin = variance_in / q2**2
    vf = (vin + 2 * (k20 + r2) + u2) / 100 + u2
    # Use the worst endpoint pair (1^2 + 4^2), including for the first pair.
    rounding = _failure_log2(1 / 40 - 2.5 / q2 - bias / 2,
                             17 * vf + k20 + r2, endpoints)
    # Split the 1/100 digit-range budget between ramp error and output
    # amplitude excess. Reserve slack for the second table's quantization.
    terms = [rounding, _failure_log2(0.009 - bias / 10, vf, endpoints),
             _failure_log2(0.00099, u2, endpoints)]
    blocks = (bits + 15) // 16
    for block in range(blocks):
        width = min(16, bits - 16 * block)
        acc = ((width + 1) // 2 + int(block > 0)) * u2
        for j in range(1, width + 1):
            variance = 4**(20 - j) * acc + k21 + k1h + r1
            terms.append(_failure_log2(1 / 8, variance + (u1 if j > 1 else 0)))
        if block + 1 < blocks:
            terms.append(_failure_log2(1 / 32, 4 * acc + k21 + k1h + r2 + u1))
            # The top bit used for carry centering is rescaled by four.
            terms.append(_failure_log2(1 / 8, 16 * u1))
    terms.append(_failure_log2(1 / 8, u1, bits - blocks + 1))
    reverse = _union_log2(terms)
    envelope = reverse_envelope(validbit=bits, basebit=2, paired=True,
                                reverse_rms=reverse_rms, input_variance=variance_in,
                                input_bias=bias)
    return 3 * endpoints + bits + blocks - 1, rounding, reverse, envelope


@dataclass(frozen=True)
class CLPXDotProductEstimate:
    output_bits: int
    forward_pbs: int
    reverse_pbs: int
    coefficient_variance: float
    forward_log2_failure: float
    decoder_log2_failure: float
    reverse_log2_failure: float
    pipeline_log2_failure: float
    envelope: ReverseEnvelope


def prefix_reverse(bits: int, input_variance: float, input_bias: float = 0.,
                   output_rms: float | None = None, *,
                   feedback_bits: int = 1) -> tuple[float, ReverseEnvelope]:
    """One sign PBS per CLPX coefficient, with weighted prefix feedback.

    Input variance is in lvl2 integer units. Bias and the optional lvl1
    output RMS floor are normalized torus quantities. Supply the PBS RMS
    before restoring the standard output amplitude. Depths 3 and 4 are
    analytical comparisons only. The conditional
    estimate assumes individual sub-Gaussian tails including FFT error.
    """
    P = default_params
    ring = P.SS2CLPXlvl2param
    if type(bits) is not int or not 1 <= bits <= ring.n:
        raise ValueError("expected a prefix within the ring")
    if any(not math.isfinite(x) or x < 0 for x in (input_bias, input_variance)):
        raise ValueError("expected finite nonnegative input variance and bias")
    if type(feedback_bits) is not int or not 1 <= feedback_bits <= 4:
        raise ValueError("expected one to four feedback bits")
    br = P.lvlh1param
    q1, qh = br.targetP.q, br.domainP.q
    src = input_variance / ring.q**2
    high = identity_key_switch_variance(P.lvl21param) / q1**2
    low = identity_key_switch_variance(P.lvl1hparam) / qh**2
    addr = address_variance(br) / qh**2
    out = _screen_pbs_variance(br, output_rms) / q1**2
    amplitude = 2.**(-feedback_bits-2)
    radius = .25 - amplitude - 2*input_bias
    base = 4*src + high + low + addr
    # The first decisions include public zero bits, with no PBS error.
    # Later decisions use weights 2^(depth-1), ..., 1.
    used = min(bits-1, feedback_bits)
    weights = [2**(feedback_bits-1-j) for j in range(used)]
    tails = [_failure_log2(amplitude, out, bits)]
    for j in range(used+1):
        count = bits-used if j == used else 1
        noise = base + out*sum(w*w for w in weights[:j])
        tails.append(_failure_log2(radius, noise, count))
    # Count each PBS error once across all uses and output decryption.
    events = 5*bits
    slack = radius - 2/ring.q - (1+sum(weights))/q1 - 2/qh
    slope = (2*math.sqrt(src) + math.sqrt(high) + math.sqrt(low)
             + math.sqrt(addr) + sum(weights)*math.sqrt(out))
    limits = {"prefix sign": slack/slope, "output": (amplitude - 1/q1)/math.sqrt(out)}
    limiting = min(limits, key=limits.get)
    cutoff = .99 * max(0., limits[limiting])
    bound = math.log2(2*events) - cutoff**2/(2*math.log(2))
    return _union_log2(tails), ReverseEnvelope(events, cutoff, limiting, min(0., bound))


def estimate_clpx_dot_product(
    *, terms: int, validbit: int = 64, w: int = 24, lanes: int = 8,
    shared: bool = True, coherent: bool = True,
    forward_rms: float | None = None, reverse_rms: float | None = None,
    phase_delta: float = 0.0, prefix: bool = False, feedback_bits: int = 1,
) -> CLPXDotProductEstimate:
    """One sum of unsigned products with deferred relinearization.

    Assume fresh conversions for each operand. The coefficient RMS grows
    linearly by default, or as sqrt(terms) for uncorrelated products.
    Charge the paper's fixed decoder allowance once per term even with
    one final relinearization. Also reserve this amount in the reverse
    input. Both the scale and this allowance are modeling assumptions.
    phase_delta bounds an additional normalized coefficient perturbation
    after accumulation. With prefix=True reverse_rms is the lvl1
    PBS scale before output restoration at the given feedback depth.
    The signed decoder combines adjacent coefficients
    with absolute weights 1 and b. The reverse input uses the raw bound.
    """
    if type(terms) is not int or terms < 1:
        raise ValueError("expected a positive integer term count")
    if type(validbit) is not int or not 1 <= validbit <= 64:
        raise ValueError("expected 1 to 64 operand bits")
    product, forward, _ = _forward_product(validbit, w, lanes, shared, forward_rms)
    bits = (terms * (2**validbit - 1)**2).bit_length()
    ring = default_params.SS2CLPXlvl2param
    if bits > ring.n:
        raise ValueError("sum exceeds the ring dimension")
    allowance = ring.q / 4 - paper_clpx_fixed_noise_threshold(P=ring)
    if not math.isfinite(phase_delta) or phase_delta < 0:
        raise ValueError("expected a finite nonnegative phase perturbation")
    if terms >= ring.q / (4 * allowance):
        raise ValueError("fixed allowances exhaust the decoder radius")
    scale = terms**2 if coherent else terms
    variance = scale * product.coefficient_variance
    fixed = terms * allowance
    radius = ring.q / 4 - fixed - (ring.plain_modulus + 1) * phase_delta * ring.q
    if radius <= 0:
        raise ValueError("phase perturbation exhausts the decoder radius")
    decoder = _failure_log2(radius, scale * product.digit_value_variance, bits)
    forward = min(0.0, forward + math.log2(terms))
    bias = fixed / ring.q + phase_delta
    if prefix:
        count = bits
        reverse, envelope = prefix_reverse(
            bits, variance, bias, reverse_rms, feedback_bits=feedback_bits)
    else:
        if feedback_bits != 1:
            raise ValueError("weighted feedback requires prefix=True")
        count, _, reverse, envelope = _paired_reverse(bits, variance, reverse_rms, bias)
    return CLPXDotProductEstimate(
        bits, 2 * validbit * terms, count, variance, forward, decoder, reverse,
        _union_log2([forward, decoder, reverse]), envelope,
    )


@dataclass(frozen=True)
class CLPXMatrixProductEstimate:
    output_bits: int
    forward_pbs: int
    reverse_pbs: int
    forward_log2_failure: float
    decoder_log2_failure: float
    reverse_log2_failure: float
    pipeline_log2_failure: float
    conditional_reverse_log2_failure: float


def aggregate_clpx_matrix(*, rows: int, cols: int, entry: CLPXDotProductEstimate
                          ) -> CLPXMatrixProductEstimate:
    """Union over distinct input conversions and all output cells.

    Each entry uses one row and one column of equally wide operands.
    Reuse can correlate cells. Only the marginal estimates are needed.
    """
    if any(type(n) is not int or n < 1 for n in (rows, cols)):
        raise ValueError("expected positive integer matrix dimensions")
    outputs = rows * cols
    shift = math.log2(outputs)
    forward = min(0., entry.forward_log2_failure + math.log2(rows + cols) - 1)
    decoder = min(0., entry.decoder_log2_failure + shift)
    reverse = min(0., entry.reverse_log2_failure + shift)
    return CLPXMatrixProductEstimate(
        entry.output_bits, entry.forward_pbs // 2 * (rows + cols),
        entry.reverse_pbs * outputs, forward, decoder, reverse,
        _union_log2([forward, decoder, reverse]),
        min(0., entry.envelope.conditional_log2_failure + shift),
    )


def estimate_clpx_matrix_product(
    *, rows: int, inner: int, cols: int, validbit: int = 64, w: int = 24,
    lanes: int = 8, shared: bool = True, coherent: bool = True,
    forward_rms: float | None = None, reverse_rms: float | None = None,
    phase_delta: float = 0.0, prefix: bool = False, feedback_bits: int = 1,
) -> CLPXMatrixProductEstimate:
    """Pack each input once and evaluate one deferred dot product per cell."""
    entry = estimate_clpx_dot_product(
        terms=inner, validbit=validbit, w=w, lanes=lanes, shared=shared,
        coherent=coherent, forward_rms=forward_rms, reverse_rms=reverse_rms,
        phase_delta=phase_delta, prefix=prefix, feedback_bits=feedback_bits)
    return aggregate_clpx_matrix(rows=rows, cols=cols, entry=entry)


def estimate_radix4_product(
    *, terms: int = 1, coherent: bool = True, lanes: int = 4,
    rotation=None, forward_rms: float | None = None, reverse_rms: float | None = None,
    pair_rms: float | None = None,
) -> CLPXDotProductEstimate:
    """Two 64-bit operands per term with alternating +/-1/16 and +/-1/8 inputs.

    The 24-place four-lane implementation returns bits with the prefix
    switch. Eight lanes are a hypothetical address-noise comparison.
    pair_rms is the normalized RMS of the sum of both input errors before
    switching. Default to independent fresh encryptions. Multiplication
    uses a digit l1 bound in place of the binary Hamming weight.
    """
    if type(terms) is not int or terms < 1:
        raise ValueError("expected a positive integer term count")
    if lanes not in (4, 8):
        raise ValueError("expected four or eight radix-four lanes")
    p = default_params
    ring = p.SS2CLPXlvl2param
    if rotation is None:
        rotation = p.CLPX2TFHElvlh2param
    if (rotation.domainP is not p.lvlhalfparam or rotation.targetP.n != ring.n
            or rotation.targetP.q != ring.q):
        raise ValueError("incompatible rotation key")
    if pair_rms is None:
        pair_var = 2*p.lvl1param.σ
    else:
        if not math.isfinite(pair_rms) or not 0 <= pair_rms <= .5:
            raise ValueError("invalid normalized input pair RMS")
        pair_var = (pair_rms*p.lvl1param.q)**2
    address = (identity_key_switch_variance(p.lvl1hparam, pair_var)
               + address_variance(rotation, lanes)) / p.lvlhalfparam.q**2
    forward = _failure_log2(1/16, address, 64*terms)
    # A coefficient receives shifts of a single parity because each digit
    # starts two positions later. Distinct digits use distinct rotations.
    weight = max(sum(4**((23-j) % (24//lanes)) for j in range(parity, 24, 2))
                 for parity in (0, 1))
    # sum_{i>=0} 3 * 2^(-26-2i) = 2^-24 in normalized units.
    packed = annihilatecalc(ring, weight*_screen_pbs_variance(rotation, forward_rms)
                            + (ring.q * 2.**-24)**2)
    variance = paper_clpx_multiplication_variance(packed, packed, 96, 96, P=ring)
    variance *= terms**2 if coherent else terms
    width = (terms * (2**64 - 1)**2).bit_length()
    bias = terms * (.25 - paper_clpx_fixed_noise_threshold(P=ring)/ring.q)
    if bias >= .25:
        raise ValueError("fixed allowances exhaust the decoder radius")
    decoder = _failure_log2(.25-bias, 9*variance/ring.q**2, width)
    reverse, envelope = prefix_reverse(width, variance, bias, reverse_rms)
    return CLPXDotProductEstimate(
        width, 64*terms, width, variance, forward, decoder, reverse,
        _union_log2([forward, decoder, reverse]), envelope)


@dataclass(frozen=True)
class CLPXRefreshEstimate:
    output_bits: int
    forward_pbs: int
    refresh_pbs: int
    reverse_pbs: int
    forward_log2_failure: float
    refresh_log2_failure: float
    reverse_log2_failure: float
    pipeline_log2_failure: float
    conditional_switch_log2_failure: float


def estimate_clpx_refresh_chain(
    *, factors: int = 3, balanced: bool = False, places: int = 24,
    rotation=None, forward_rms: float | None = None, reverse_rms: float | None = None,
) -> CLPXRefreshEstimate:
    """64-bit switched factors, fused CLPX refresh at each internal edge.

    Assume correct refresh decisions restore the initial per-coefficient
    variance bound. Use the full diagonal weight at all widths. Conditional
    estimates cover refresh and final prefix decisions given valid input
    residues and marginal tails, excluding original forward decisions.
    """
    if type(factors) is not int or factors < 2:
        raise ValueError("expected at least two factors")
    if balanced and factors & (factors-1):
        raise ValueError("balanced tree needs a power of two factors")
    p = default_params
    ring = p.SS2CLPXlvl2param
    if places not in (24, 26) or 64*factors > ring.n:
        raise ValueError("expected a 24/26-place chain fitting the ring")
    if rotation is None:
        rotation = p.CLPX2TFHElvlh2param
    if (rotation.domainP is not p.lvlhalfparam or rotation.targetP.n != ring.n
            or rotation.targetP.q != ring.q):
        raise ValueError("incompatible rotation key")
    # Full overlaps only. A longer packed number adds positions, not
    # overlapping terms per position.
    lengths = [4 if j < places-24 else 3 for j in range(8)]
    weight = sum(4**r for length in lengths for r in range(length))
    lut = _screen_pbs_variance(rotation, forward_rms) / ring.q**2
    packed = annihilatecalc(ring, ring.q**2 * (weight*lut + 4.**(-places-1)))
    bias = .25 - paper_clpx_fixed_noise_threshold(P=ring)/ring.q
    q1, qh = p.lvl1param.q, p.lvlhalfparam.q
    high = identity_key_switch_variance(p.lvl21param)/q1**2
    low = identity_key_switch_variance(p.lvl1hparam)/qh**2
    addr = address_variance(rotation, 8)/qh**2
    forward = _failure_log2(1/8, addr + identity_key_switch_variance(
        p.lvl1hparam, p.lvl1param.σ)/qh**2, 64*factors)
    stages = ([(64*2**i, 64*2**i, factors >> (i+1))
               for i in range(factors.bit_length()-1)] if balanced else
              [(64*i, 64, 1) for i in range(1, factors)])
    refresh, decoder, conditional = [], [], []
    count = 0
    for lhs, rhs, copies in stages:
        width = lhs+rhs
        variance = paper_clpx_multiplication_variance(packed, packed, lhs, rhs, P=ring)
        src = variance/ring.q**2
        decoder.append(_failure_log2(.25-bias, 9*src, copies*width))
        if width == 64*factors:
            reverse, env = prefix_reverse(width, variance, bias, reverse_rms)
            conditional.append(env.conditional_log2_failure)
            break
        count += copies*width
        # The final lane supplies +/-1/32, scaled by four for feedback.
        base = 4*src + high + low + addr
        radius = 1/8 - 2*bias
        refresh.extend((_failure_log2(radius, base, copies),
                        _failure_log2(radius, base+16*lut, copies*(width-1))))
        slack = radius - 2/ring.q - 1/q1 - 2/qh - 4/ring.q
        slope = (2*math.sqrt(src) + math.sqrt(high) + math.sqrt(low)
                 + math.sqrt(addr) + 4*math.sqrt(lut))
        cutoff = .99*max(0., slack/slope)
        # Input, two key switches, rounded address and a feedback-lane error.
        conditional.append(math.log2(2*5*copies*width) - cutoff**2/(2*math.log(2)))
    return CLPXRefreshEstimate(
        width, 64*factors, count, width, forward, _union_log2(refresh), reverse,
        _union_log2([forward, *decoder, *refresh, reverse]), _union_log2(conditional))
