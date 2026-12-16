#!/usr/bin/env python3

import math
import unittest

import numpy as np

from python.noiseestimation.clpx import (
    _failure_log2,
    address_variance,
    digit_radius,
    estimate_switched_product,
    estimate_paired_product,
    estimate_clpx_dot_product,
    estimate_clpx_refresh_chain,
    estimate_radix4_product,
    estimate_clpx_matrix_product,
    estimate_clpx_to_tlwes,
    estimate_clpx_multiplication_depth,
    estimate_tlwes_to_clpx,
    paper_clpx_fixed_noise_threshold,
    pbs_input_margin_log2,
    reverse_lvl2_pbs_variance,
    reverse_envelope,
    prefix_reverse,
)
from python.noiseestimation.params import clpx as params
from python.noiseestimation.keyvariation import iks_rounding_variance, iksnoisecalc


class CLPXNoiseTest(unittest.TestCase):
    def test_switch_rounding_by_enumeration(self):
        # Enumerate every mask, body and secret for one coefficient.
        class Source:
            q, n, k = 32, 1, 1

        class Target:
            pass

        def residual(step):
            return (np.arange(Source.q) + step // 2) % step - step // 2

        for secret in ([0, 1], [-1, 0, 1]):
            Source.expectation_key_coefficient = np.mean(secret)
            Source.variance_key_coefficient = np.var(secret)
            for Target.q in (8, 32, 64):
                for precision in (1, 3, 5):
                    mask = residual(Source.q >> precision)
                    body = residual(max(1, Source.q // Target.q))
                    error = (np.outer(secret, mask)[:, :, None] - body) * (
                        Target.q / Source.q
                    )
                    self.assertAlmostEqual(
                        iks_rounding_variance(Source, Target, precision),
                        float(np.var(error)),
                    )

    def test_switch_row_allowance(self):
        key = params.lvl2hparam
        high, low = key.domainP, key.targetP
        rounding = iks_rounding_variance(high, low, 15)
        self.assertAlmostEqual(math.sqrt(rounding) / low.q, 0.00032552083333)
        expected = rounding + high.n * high.k * key.t * low.α**2
        self.assertEqual(iksnoisecalc(key), expected)
        self.assertEqual(iksnoisecalc(low, high, key), expected)

    def test_paired_rounding_and_prefix(self):
        # Exhaust all 2N address positions, including ties and the negated half.
        n = params.CLPX2TFHElvlh2param.targetP.n
        addresses = np.arange(2*n)
        segment = (10*(addresses % n) + n//2)//n
        table = np.where(addresses < n, 1, -1)*np.minimum(segment, 10-segment)
        for d in range(-5, 6):
            delta = (20*addresses - 2*n*d + 20*n) % (40*n) - 20*n
            self.assertTrue(np.all(table[np.abs(delta) < n] == d))
        # Integer model for both choices of half at successive endpoints.
        q = 1 << 18
        product = np.arange(65536)

        def ramp(x):
            x = x % q
            return np.where(x < q//2, x, q//2-x)

        def representatives(bits):
            phase = -product*(q >> (bits+1))
            return [2*ramp(ramp(phase + h)) for h in (0, q//2)]

        for bits in range(1, 17):
            width = 1 if bits % 2 else 2
            start = bits-width
            for a in representatives(start) if start else [0]:
                for b in representatives(bits):
                    numerator = a - (b << width)
                    self.assertTrue(np.all(numerator % q == 0))
                    digit = numerator // q
                    self.assertTrue(np.all(np.abs(digit) <= 5))
                    prefix = -(a << start) // q
                    np.testing.assert_array_equal(
                        prefix + (digit << start), -(b << bits) // q)
                    self.assertTrue(np.all((prefix + (digit << start) - product) % (1 << bits) == 0))


    def test_paired_bits_and_carry(self):
        # Denominator 2^22 makes the accumulator, guard, and all offsets exact.
        q = 1 << 22
        z = np.arange(-2 * 65536, 2 * 65536, dtype=np.int64)
        accumulator = 4*z + 1
        previous = -q//8
        recovered = np.zeros_like(z)
        for j in range(1, 17):
            address = ((accumulator << (20-j)) - previous) % q
            bit = (address >= q//2).astype(np.int64)
            np.testing.assert_array_equal(bit, (z >> (j-1)) & 1)
            recovered += bit << (j-1)
            dist = np.abs((address + q//4) % (q//2) - q//4)
            self.assertTrue(dist.min() >= q//8)
            previous = (2*bit-1) * (q//32 if j == 16 else q//8)
        carry_address = (2*accumulator - previous) % q
        dist = np.abs((carry_address + q//16) % (q//8) - q//16)
        self.assertTrue(dist.min() >= q//32)
        r = (carry_address // (q//8)) % 4
        carry = np.where(carry_address >= q//2, -1, 1) * np.minimum(r, 4-r)
        np.testing.assert_array_equal(recovered + 65536*carry, z)


    def test_shared_rotation_and_fft_floor(self):
        cfg = dict(validbit=64, w=24, lanes=8)
        separate = estimate_paired_product(**cfg)
        shared = estimate_paired_product(**cfg, shared=True)
        self.assertLess(shared.packed_variance, separate.packed_variance)
        self.assertEqual(shared.forward_log2_failure, separate.forward_log2_failure)
        self.assertAlmostEqual(shared.forward_log2_failure, -181.1553, places=4)
        self.assertEqual(shared.total_reverse_pbs, 327)
        low = estimate_paired_product(**cfg, shared=True, forward_rms=1e-12,
                                      reverse_rms=1e-12)
        self.assertEqual(low, shared)
        measured = estimate_paired_product(**cfg, shared=True, forward_rms=4.8e-9,
                                           reverse_rms=5.5e-9)
        self.assertGreater(measured.packed_variance, shared.packed_variance)
        self.assertGreater(measured.reverse_log2_failure, shared.reverse_log2_failure)
        self.assertEqual(measured.envelope.limiting_decision, "bit")
        self.assertLess(measured.pipeline_log2_failure, -64)
        self.assertGreater(measured.envelope.conditional_log2_failure, -64)
        stressed = estimate_paired_product(**cfg, forward_rms=3.4e-8, reverse_rms=5.5e-9)
        self.assertGreater(stressed.pipeline_log2_failure, -64)

    def test_invalid_shared_parameters(self):
        for options in (dict(lanes=3), dict(lanes=8, w=20), dict(forward_rms=-1),
                        dict(reverse_rms=math.nan), dict(forward_rms=math.inf)):
            with self.assertRaises(ValueError):
                estimate_paired_product(validbit=64, **({"w": 24} | options))
        with self.assertRaises(ValueError):
            estimate_tlwes_to_clpx(rotationP=params.lvlh1param)

    def test_radix4_forward(self):
        est = estimate_radix4_product(forward_rms=4.8e-9)
        self.assertEqual((est.forward_pbs, est.reverse_pbs), (64, 128))
        self.assertLess(est.pipeline_log2_failure, -64)
        eight = estimate_radix4_product(lanes=8, forward_rms=4.8e-9)
        self.assertGreater(eight.forward_log2_failure, -64)
        self.assertLess(eight.coefficient_variance, est.coefficient_variance)
        noisy = estimate_radix4_product(pair_rms=.01)
        self.assertGreater(noisy.forward_log2_failure, -64)
        for args in (dict(terms=0), dict(lanes=2), dict(pair_rms=-1)):
            with self.assertRaises(ValueError):
                estimate_radix4_product(**args)

    def test_radix4_accumulation(self):
        one = estimate_radix4_product()
        eight = estimate_radix4_product(terms=8)
        self.assertEqual((eight.forward_pbs, eight.reverse_pbs), (512, 131))
        self.assertEqual(eight.coefficient_variance, 64*one.coefficient_variance)
        self.assertEqual(estimate_radix4_product(terms=8, coherent=False).coefficient_variance,
                         8*one.coefficient_variance)

    def test_clpx_refresh_chain(self):
        cfg = dict(forward_rms=4.73e-9, reverse_rms=.001346)
        one = estimate_clpx_refresh_chain(factors=2, **cfg)
        self.assertEqual(one.refresh_pbs, 0)
        ref = estimate_clpx_dot_product(terms=1, prefix=True, **cfg)
        self.assertAlmostEqual(one.pipeline_log2_failure, ref.pipeline_log2_failure)
        for n, tree, expected in ((3, False, 128), (4, True, 256), (4, False, 320)):
            est = estimate_clpx_refresh_chain(factors=n, balanced=tree, **cfg)
            self.assertEqual((est.forward_pbs, est.refresh_pbs, est.reverse_pbs),
                             (64*n, expected, 64*n))
            self.assertLess(est.pipeline_log2_failure, -64)
        for cfg in (dict(factors=1), dict(factors=33), dict(places=23), dict(balanced=True)):
            with self.assertRaises(ValueError):
                estimate_clpx_refresh_chain(**cfg)

    def test_prefix_reverse(self):
        one, env = prefix_reverse(1, 0)
        two, env2 = prefix_reverse(2, 0)
        self.assertEqual((env.events, env2.events), (5, 10))
        self.assertGreater(two, one)
        self.assertLess(env2.cutoff, env.cutoff)
        self.assertEqual(prefix_reverse(2, 0, 1/16)[0], 0.)
        for args in ((0, 1), (2049, 1), (1, -1), (1, 0, -1)):
            with self.assertRaises(ValueError):
                prefix_reverse(*args)

    def test_weighted_prefix(self):
        variance = (.003665 * params.SS2CLPXlvl2param.q)**2
        results = [prefix_reverse(131, variance, output_rms=.001346, feedback_bits=k)
                   for k in range(1, 5)]
        self.assertEqual(results[0], prefix_reverse(131, variance, output_rms=.001346))
        self.assertEqual([e.events for _, e in results], [655]*4)
        self.assertLess(results[1][0], results[0][0])
        self.assertLess(results[1][1].conditional_log2_failure+6, -100)
        self.assertEqual(max(range(4), key=lambda i: results[i][1].cutoff), 1)
        for k in (0, 5, 1.5, True):
            with self.assertRaises(ValueError):
                prefix_reverse(2, variance, feedback_bits=k)
        with self.assertRaises(ValueError):
            estimate_clpx_dot_product(terms=8, feedback_bits=2)
        mat = estimate_clpx_matrix_product(rows=8, inner=8, cols=8,
                                           prefix=True, feedback_bits=2)
        self.assertEqual((mat.forward_pbs, mat.reverse_pbs), (8192, 8384))
        bounds = [prefix_reverse(n, variance, feedback_bits=2)[1].cutoff for n in range(1, 5)]
        self.assertGreater(bounds[0], bounds[1])
        self.assertGreater(bounds[1], bounds[2])
        self.assertEqual(bounds[2], bounds[3])

    def test_prefix_matrix(self):
        dot = estimate_clpx_dot_product(terms=8, prefix=True)
        paired = estimate_clpx_dot_product(terms=8)
        self.assertEqual((dot.reverse_pbs, paired.reverse_pbs), (131, 337))
        self.assertEqual(dot.forward_log2_failure, paired.forward_log2_failure)
        self.assertEqual(dot.decoder_log2_failure, paired.decoder_log2_failure)
        mat = estimate_clpx_matrix_product(rows=8, inner=8, cols=8, prefix=True)
        self.assertEqual(mat.forward_pbs + mat.reverse_pbs, 16576)
        self.assertAlmostEqual(mat.reverse_log2_failure, min(0., dot.reverse_log2_failure+6))
        noisy, _ = prefix_reverse(131, dot.coefficient_variance, output_rms=.02)
        self.assertGreater(noisy, dot.reverse_log2_failure)

    def test_matrix_phase_delta(self):
        cfg = dict(rows=8, inner=8, cols=8)
        original = estimate_clpx_matrix_product(**cfg)
        fft = estimate_clpx_matrix_product(**cfg, phase_delta=2**-24)
        self.assertEqual(fft.forward_log2_failure, original.forward_log2_failure)
        self.assertGreater(fft.decoder_log2_failure, original.decoder_log2_failure)
        self.assertGreater(fft.reverse_log2_failure, original.reverse_log2_failure)
        for invalid in (-1, float("nan"), float("inf"), .1):
            with self.assertRaises(ValueError):
                estimate_clpx_matrix_product(**cfg, phase_delta=invalid)

    def test_matrix_product_counts(self):
        est = estimate_clpx_matrix_product(rows=2, inner=3, cols=5)
        self.assertEqual(est.forward_pbs, 21 * 64)
        self.assertEqual(est.reverse_pbs, 10 * (3 * 65 + 130 + 8))
        for shape in ((0, 3, 2), (2, -1, 2), (2, 3, True), (1.5, 2, 2)):
            with self.assertRaises(ValueError):
                estimate_clpx_matrix_product(rows=shape[0], inner=shape[1], cols=shape[2])

    def test_matrix_product_noise(self):
        for coherent in (False, True):
            dot = estimate_clpx_dot_product(terms=8, coherent=coherent)
            cell = estimate_clpx_matrix_product(rows=1, inner=8, cols=1, coherent=coherent)
            self.assertAlmostEqual(cell.pipeline_log2_failure, dot.pipeline_log2_failure)
            est = estimate_clpx_matrix_product(rows=8, inner=8, cols=8, coherent=coherent)
            self.assertEqual((est.output_bits, est.forward_pbs, est.reverse_pbs),
                             (131, 8192, 21568))
            self.assertAlmostEqual(est.forward_log2_failure, dot.forward_log2_failure + 3)
            self.assertAlmostEqual(est.reverse_log2_failure, min(0., dot.reverse_log2_failure + 6))
            self.assertEqual(est.conditional_reverse_log2_failure,
                             min(0., dot.envelope.conditional_log2_failure + 6))

    def test_dot_product_width_and_counts(self):
        for terms, width, count in [(1, 128, 327), (2, 129, 332),
                                    (4, 130, 333), (8, 131, 337)]:
            est = estimate_clpx_dot_product(terms=terms)
            self.assertEqual(est.output_bits, width)
            self.assertEqual(est.forward_pbs, 128 * terms)
            self.assertEqual(est.reverse_pbs, count)
            self.assertEqual(est.envelope.events,
                             10 * ((width + 1) // 2) + 4 * (width + (width - 1) // 16))
        # The three products of one-bit operands sum to at most three.
        small = estimate_clpx_dot_product(terms=3, validbit=1)
        self.assertEqual((small.output_bits, small.reverse_pbs), (2, 5))
        for invalid in (0, -1, 1.5, True, 10**9):
            with self.assertRaises(ValueError):
                estimate_clpx_dot_product(terms=invalid)

    def test_dot_product_scales(self):
        cfg = dict(forward_rms=4.724422357e-9, reverse_rms=5.475076735e-9)
        one = estimate_clpx_dot_product(terms=1, **cfg)
        single = estimate_paired_product(validbit=64, lanes=8, w=24, shared=True, **cfg)
        self.assertEqual(one.coefficient_variance, single.product.coefficient_variance)
        self.assertEqual(one.decoder_log2_failure, single.product.union_log2_failure)
        linear = estimate_clpx_dot_product(terms=8, **cfg)
        independent = estimate_clpx_dot_product(terms=8, coherent=False, **cfg)
        self.assertEqual(linear.coefficient_variance, 64 * one.coefficient_variance)
        self.assertEqual(independent.coefficient_variance, 8 * one.coefficient_variance)
        self.assertAlmostEqual(linear.forward_log2_failure, one.forward_log2_failure + 3)
        self.assertAlmostEqual(linear.pipeline_log2_failure, -22.1671, places=4)
        self.assertAlmostEqual(independent.pipeline_log2_failure, -113.9901, places=4)
        self.assertLess(estimate_clpx_dot_product(terms=4, **cfg).pipeline_log2_failure, -64)
        self.assertGreater(independent.envelope.conditional_log2_failure, -64)

    def test_paired_product(self):
        result = estimate_paired_product(validbit=64, w=24)
        self.assertEqual(result.total_reverse_pbs, 327)
        self.assertAlmostEqual(result.pipeline_log2_failure, -88.02618, places=4)
        self.assertEqual(result.envelope.events, 1180)
        self.assertEqual(result.envelope.limiting_decision, "rounding")
        self.assertAlmostEqual(result.envelope.conditional_log2_failure, -3.68946, places=4)
        self.assertGreater(estimate_paired_product(validbit=64, w=20).pipeline_log2_failure, -64)
        for bits, count in [(1, 5), (8, 40), (9, 46)]:
            self.assertEqual(estimate_paired_product(validbit=bits, w=24).total_reverse_pbs, count)

    def switch_estimate(self, w: int):
        return estimate_tlwes_to_clpx(
            validbit=128,
            num_multi=4,
            shift=w // 4 - 1,
            w=w,
            iksP=params.lvl1hparam,
            bkP=params.SS2CLPXlvlh2param,
            sskP=params.SS2CLPXlvl22param,
        )

    def multiplication_estimate(self, w: int):
        switch = self.switch_estimate(w)
        return estimate_clpx_multiplication_depth(
            initial_coefficient_variance=switch.packed_variance,
            validbit=128,
            num_multi=4,
            shift=w // 4 - 1,
            w=w,
            max_multiplications=1,
            P=params.SS2CLPXlvl2param,
            iksP=params.lvl1hparam,
            bkP=params.SS2CLPXlvlh2param,
            sskP=params.SS2CLPXlvl22param,
            model="paper",
        )

    def test_delta_b_approximation_variance(self):
        estimate = self.switch_estimate(20)
        self.assertEqual(math.log2(estimate.approximation_variance), 86.0)

    def test_paper_w_transition(self):
        self.assertEqual(self.multiplication_estimate(16).steps[1].status, "FAIL")
        # The per-position tail passes at 20 bits but the union over
        # 256 positions fails. Raising w to 24 clears both screens.
        step = self.multiplication_estimate(20).steps[1]
        self.assertEqual(step.status, "FAIL")
        self.assertAlmostEqual(step.union_log2_failure, step.log2_failure + 8)
        self.assertEqual(self.multiplication_estimate(24).steps[1].status, "OK")
        self.assertLess(
            self.multiplication_estimate(20).steps[1].log2_failure, -64.0
        )

    def test_relinearization_width_is_not_delta_b_width(self):
        expected = paper_clpx_fixed_noise_threshold(
            P=params.SS2CLPXlvl2param,
            relinearization_base=params.SS2CLPXlvl2param.B,
        )
        self.assertEqual(
            paper_clpx_fixed_noise_threshold(P=params.SS2CLPXlvl2param),
            expected,
        )

    def test_optimized_scheme_switch_decomposition(self):
        self.assertEqual(params.SS2CLPXlvl2param.l, 3)
        self.assertEqual(params.SS2CLPXlvl2param.Bbit, 13)

        class OriginalSS2CLPXParam(params.SS2CLPXlvl2param):
            l = 4
            lₐ = l
            ℬbit = 9
            ℬₐbit = ℬbit
            ℬ = 2**ℬbit
            ℬₐ = ℬ

        class OriginalBkParam:
            domainP = params.lvlhalfparam
            targetP = OriginalSS2CLPXParam

        class OriginalSSKParam:
            t = params.lvl22param.t
            basebit = params.lvl22param.basebit
            domainP = OriginalSS2CLPXParam
            targetP = OriginalSS2CLPXParam

        original_switch = estimate_tlwes_to_clpx(
            validbit=128,
            num_multi=4,
            shift=4,
            w=20,
            iksP=params.lvl1hparam,
            bkP=OriginalBkParam,
            sskP=OriginalSSKParam,
        )
        original_mult = estimate_clpx_multiplication_depth(
            initial_coefficient_variance=original_switch.packed_variance,
            validbit=128,
            max_multiplications=1,
            P=OriginalSS2CLPXParam,
            model="paper",
        )
        optimized_log_failure = (
            self.multiplication_estimate(20).steps[1].log2_failure
        )
        original_log_failure = original_mult.steps[1].log2_failure
        self.assertLess(optimized_log_failure, -64.0)
        self.assertLess(original_log_failure, -64.0)
        # Check the separately computed log tails for the updated scale.
        self.assertAlmostEqual(optimized_log_failure, -67.33679, places=4)
        self.assertAlmostEqual(abs(optimized_log_failure - original_log_failure),
                               0.353864, places=4)

    def test_many_lut_uses_semantic_input_interval(self):
        estimate = self.switch_estimate(20)
        margin = pbs_input_margin_log2(
            params.SS2CLPXlvlh2param,
            estimate.iks_variance,
            num_out=4,
            input_plain_modulus=params.lvl1param.plain_modulus,
        )
        self.assertAlmostEqual(
            address_variance(params.SS2CLPXlvlh2param, 4),
            16 * address_variance(params.SS2CLPXlvlh2param),
        )
        self.assertAlmostEqual(margin, math.log2(
            (2**29)**2 / (estimate.iks_variance + 191 * (2**22)**2 / 12)
        ))

    def test_failure_probability_stays_in_log_domain(self):
        log_probability = _failure_log2(1.0, 1e-6)
        self.assertTrue(math.isfinite(log_probability))
        self.assertLess(log_probability, -1000.0)

    def test_clpx_to_tfhe_block_matches_data_digits(self):
        estimate = estimate_clpx_to_tlwes(validbit=13, numdigit=9, basebit=2)
        self.assertEqual(estimate.produced_tlwes, 13)
        with self.assertRaises(ValueError):
            estimate_clpx_to_tlwes(
                validbit=13, batch_size=8, numdigit=9, basebit=2
            )

    def test_reverse_switch_candidates_have_expected_counts_and_margins(self):
        current = estimate_clpx_to_tlwes(
            validbit=128, numdigit=9, basebit=2, carry_mode="legacy"
        )
        current_tuned = estimate_clpx_to_tlwes(
            validbit=128,
            numdigit=9,
            basebit=2,
            carry_mode="legacy",
            bkP02=params.CLPX2TFHElvlh2param,
        )
        base4_default = estimate_clpx_to_tlwes(
            validbit=128, numdigit=5, basebit=4, carry_mode="single"
        )
        base4_tuned = estimate_clpx_to_tlwes(
            validbit=128,
            numdigit=5,
            basebit=4,
            carry_mode="single",
            bkP02=params.CLPX2TFHElvlh2param,
        )
        self.assertEqual(current.total_pbs_count, 613)
        self.assertEqual(base4_tuned.total_pbs_count, 559)

        self.assertGreater(current.semantic_log2_failure, -128.0)
        self.assertLess(current_tuned.semantic_log2_failure, -128.0)

        # Tuning the lvl2 gadget alone cannot fix the lvl1 decisions.
        for option in (base4_default, base4_tuned):
            self.assertAlmostEqual(option.homdecomp_margin_bits, 5.3182, places=4)
            self.assertAlmostEqual(option.final_extraction_margin_bits, 5.3182, places=4)
            self.assertAlmostEqual(option.carry_margin_bits, 6.2196, places=4)
            self.assertGreater(option.semantic_log2_failure, -64.0)
        self.assertLess(
            base4_tuned.pbs02_variance,
            base4_default.pbs02_variance / (2**5),
        )

    def test_decoder_half_step(self):
        P = params.SS2CLPXlvl2param
        self.assertEqual((params.lvl2hparam.t, params.lvl2hparam.basebit), (3, 5))
        self.assertLess(paper_clpx_fixed_noise_threshold(P=P), P.q / 4)
        self.assertGreater(paper_clpx_fixed_noise_threshold(P=P), 0.249 * P.q)

    def test_ramp_propagates_input_error(self):
        kwargs = dict(validbit=128, bkP02=params.CLPX2TFHElvlh2param)
        small = estimate_clpx_to_tlwes(input_variance=0, **kwargs)
        large = estimate_clpx_to_tlwes(input_variance=2**116, **kwargs)
        # In normalized units the two neighboring slopes are 1/8 and -2/8.
        def variance(est):
            return 2**(-est.rounded_digit_margin_bits) / 32**2
        self.assertAlmostEqual(variance(large) - variance(small),
                               5 * 2**(-12) / 64, places=14)
        self.assertEqual(small.homdecomp_margin_bits, large.homdecomp_margin_bits)

    def test_all_payloads_and_signed_carries(self):
        # Exact binary fractions. Replay the C++ table signs independently
        # for every low 16-bit residue and all seven possible carries.
        for p in (2, 4):
            H = 1 << p
            values = np.arange(-3 * 65536, 4 * 65536, dtype=np.int64)
            signs = []
            output = np.zeros_like(values)
            digit_count = 1 + 20 // p
            for j in range(digit_count):
                phase = (values + 0.25) / H**j
                if j:
                    phase = phase + signs[-1] / (4 * H) - 1 / (2 * H)
                centered = phase + 1 / (2 * H)
                sign = np.where(centered % 1 < 0.5, 1, -1)
                signs.append(sign)
                radius = np.abs(centered - np.rint(2 * centered) / 2)
                self.assertGreaterEqual(radius.min(), digit_radius(j, p))
                if 1 <= j <= 16 // p:
                    for k in range(p):
                        shift = 1 << (p - k - 1)
                        x = centered * shift
                        distance = np.abs(x - np.rint(2 * x) / 2)
                        self.assertGreaterEqual(distance.min(), digit_radius(j, p) * shift)
                        output |= ((x % 1 >= 0.5).astype(np.int64) << ((j-1)*p+k))
                if j == 1 + 16 // p:
                    low = centered
            np.testing.assert_array_equal(output, values % 65536)
            if p == 4:
                interval = np.floor((low % 0.5) * 16)
                carry = signs[-1] * np.minimum(interval, 8 - interval)
            else:
                shifted = np.where((2 * low) % 1 < 0.5, 1, -1)
                carry = 2 * signs[-1] - 0.5 - signs[-2] - 0.5 * shifted
            np.testing.assert_array_equal(carry, values // 65536)

    def test_full_width_pipeline(self):
        old = estimate_switched_product(validbit=64, w=20, basebit=4)
        narrow = estimate_switched_product(validbit=64, w=20, basebit=2)
        tuned = estimate_switched_product(validbit=64, w=24, basebit=2)
        self.assertGreater(old.pipeline_log2_failure, -64)
        self.assertGreater(narrow.pipeline_log2_failure, -64)
        self.assertLess(tuned.pipeline_log2_failure, -64)
        self.assertEqual(tuned.reverse.input_variance, tuned.product.coefficient_variance)
        self.assertEqual(tuned.reverse.total_pbs_count, 613)
        self.assertAlmostEqual(tuned.product.union_log2_failure,
                               tuned.product.log2_failure + 7)
        self.assertAlmostEqual(tuned.reverse.log2_failure,
                               _failure_log2(2**29, tuned.reverse.output_variance, 128))
        for w, p in ((0, 2), (19, 2), (20, 3)):
            with self.assertRaises(ValueError):
                estimate_switched_product(validbit=64, w=w, basebit=p)

    def test_envelope_recomputes_archived_single_block(self):
        # TFHEpp docs/clpx-reverse-fixed760-small-key-bound.json used
        # the earlier rounding model. Reuse its input with corrected rounding.
        args = dict(validbit=16, basebit=2, input_variance=2**109.20114828158572)
        old = reverse_envelope(products=256, **args)
        self.assertEqual(old.events, 61952)
        self.assertAlmostEqual(old.conditional_log2_failure, -41.04210828)
        self.assertAlmostEqual(
            old.conditional_log2_failure - reverse_envelope(**args).conditional_log2_failure,
            8,
        )

    def test_envelope_counts_carry_primitives(self):
        for p, extra in ((2, 8), (4, 3)):
            args = dict(basebit=p, input_variance=0)
            one = reverse_envelope(validbit=16, **args)
            eight = reverse_envelope(validbit=128, **args)
            # One key switch per carry digit and one address/output
            # pair per transfer PBS at each of the seven boundaries.
            self.assertEqual(eight.events, 8 * one.events + 7 * extra)
            self.assertLessEqual(eight.cutoff, one.cutoff)
        for invalid in (float("nan"), float("inf"), -1):
            with self.assertRaises(ValueError):
                reverse_envelope(validbit=128, basebit=2, input_variance=invalid)

    def test_reverse_lvl2_candidate_keeps_four_gadget_rows(self):
        self.assertEqual(params.CLPX2TFHElvl2param.l, params.lvl2param.l)
        self.assertEqual(params.CLPX2TFHElvl2param.Bbit, 10)
        candidates = {
            bgbit: reverse_lvl2_pbs_variance(bgbit)
            for bgbit in range(8, 13)
        }
        self.assertEqual(min(candidates, key=candidates.get), 10)


if __name__ == "__main__":
    unittest.main()
