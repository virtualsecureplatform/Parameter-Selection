# Parameter-Selection
To determine TFHE's parameter, run lwe-estimator.

## Lean checker for one Boolean PBS

The [Lean checker](lean/FormalProof4FHE/docs/PBSCheck.md) verifies a
per-bootstrap error budget for conventional TFHEpp bootstrapping.
From `lean/FormalProof4FHE`, run `scripts/pbs-check search tfhepp 40 fresh rn45`.
For `2^-40` this selects 8 switching rows of 2 bits and 3 gadget levels of
8 bits. Use `--tfhepp-proof` before `search` to check the local transform
coefficients and export a replayable proof for the Lean word program
under ideal sampling. For the stronger goal of restoring a phase error
below 1/90 of a turn, use `--radius 90` before `search`. It selects
`4 4 7 4` under independent evaluation-key errors for that call.
Cryptographic security requires separate assessment.

For unchanged stock parameters `7 2 3 6`, run `scripts/pbs-check --tfhepp-proof stock`.
The [stock theorem](lean/FormalProof4FHE/docs/PBSCheck.md#stock-parameters-without-gaussian-accumulated-noise)
proves a `2^-40` bound for one fresh Boolean PBS in the Lean word model.
It derives both rounding tails from independent uniform 32-bit shared
prefix and bootstrapping-key mask words, independent of the certified
input and key error words. The secret, suffix masks and switching masks
may be fixed. No accumulated noise law is required. The certificate
checks the local FFT table. Realizing the primitive laws with the C++
sampler requires separate analysis.

The [stock two-input proof](lean/FormalProof4FHE/docs/PBSCheck.md#stock-nand-and-xor)
covers NAND and XOR on two independent fresh encryptions. Run
`scripts/pbs-check stock nand` or `scripts/pbs-check stock xor` in
the Lean directory. For stock sampled secrets, masks and primitive
errors, a single `2^-40` budget covers both gates on the same two
ciphertexts and evaluation key. The probability of a wrong bit or
an extracted TLWE phase distance of at least `1/44` turn is at most
`2^-41` per gate. The inclusive maximum on success is 97,612,893 word
units. Use
`scripts/pbs-check --tfhepp-proof stock xor` to export the Lean theorem
with the local TFHEpp transform table. For a fixed secret,
`scripts/pbs-check stock-key LOW HIGH D` checks a joint radius below
`1/D` using the exact nonzero counts for the binary prefix and full key.

For [two consecutive stock gates](lean/FormalProof4FHE/docs/PBSCheck.md#two-consecutive-stock-gates),
a single `2^-40` budget covers both decoded bits and both output radii.
The second gate takes a fresh independent encryption on the left and
the first output on the right. With one shared evaluation key, the
radii are below `1/44` and `1/42` turn respectively. With independent
evaluation keys under the same secret, both are below `1/44` turn.

For [arbitrary-depth shared-key chains](lean/FormalProof4FHE/docs/PBSCheck.md#arbitrary-depth-shared-key-chains),
Lean proves a radius below `1/42` turn at every gate. A fixed chain of
`D` NAND/XOR gates has joint failure probability at most `D * 2^-41`.
Each subsequent gate needs a fresh independent left encryption and
takes the preceding output on the right.

For [two previously bootstrapped operands](lean/FormalProof4FHE/docs/PBSCheck.md#two-previously-bootstrapped-operands),
the Lean circuit evaluator uses one fresh encryption of torus zero per
bootstrap. NAND takes one bootstrap and XOR takes three. The proof
covers arbitrary wire reuse and one shared key. The four-input examples
each certify the whole circuit at `2^-40`, including both predecessor
NANDs. For [conventional NAND circuits](lean/FormalProof4FHE/docs/PBSCheck.md#conventional-nand-circuits-with-arbitrary-wiring)
without extra ciphertexts, Lean bounds the risk for `G` gates by
`G * 2973 / 2^53` plus the probability of a first failure on an untested
new feedback query, for at most `2G` inputs. A second bound covers additional
dependent histories by counting switch masks. A repeated labeled rotation
code certifies all future steps of a safe repeated-operand chain.
The general `2^-40` target remains open.

For a [numbered shared-key NAND circuit](lean/FormalProof4FHE/docs/PBSCheck.md#checking-a-numbered-nand-circuit),
run the following commands in `lean/FormalProof4FHE`.

```sh
scripts/pbs-check stock-circuit 84 joint 2 0,1 0,2 1,2 3,4
scripts/pbs-check stock-chain self 5323
scripts/pbs-check stock-chain self 5297 76 joint
```

The first checks all four gates of XOR at $1/84$ turn and $2^{-40}$ jointly. Inputs
are wires 0 and 1 and the results are wires 2 through 5 in order.
The second checks repeated self-NANDs at $1/84$ turn with a joint
budget of $5323/2^{41}$. The third uses a single $2^{-40}$ budget
for 5,297 self-NANDs at $1/76$ turn.
Use `--tfhepp-proof` before the command name to export
a checked theorem with local transform coefficients.

[One weighted count of stalled requests](lean/FormalProof4FHE/docs/PBSCheck.md#a-single-weighted-count-of-stalls)
certifies 5,327 linked NANDs at $1/82$ turn, 5,326 at $1/84$ or
5,319 at $1/86$ with joint failure at most $G/2^{40}$. Each gate
after the first uses its predecessor at least once. One $2^{-40}$
budget covers 5,297 at $1/76$. With 2,048 arbitrarily wired opening
gates and a linked continuation, the bound is $G/2^{40}$ at $1/84$
through 5,319 distinct requests. All gates use the same key and
reuse the original ciphertexts.

[Summing the charges for groups of requests](lean/FormalProof4FHE/docs/PBSCheck.md#summing-the-charges-for-groups-of-requests)
certifies 2,539 distinct NAND requests at $1/84$ turn, 2,538 at
$1/85$ or 2,530 at $1/86$ for arbitrary wiring and joint failure
at most $G/2^{40}$. A single $2^{-40}$ budget covers 2,505 at
$1/77$. These checks include fan-out and repeated operands.

[Arbitrary-wiring 3,000-gate certification](lean/FormalProof4FHE/docs/PBSCheck.md#arbitrary-wiring-3000-gate-certification-circuitfringewide)
(`Circuit.FringeWide`) expands the unrestricted arbitrary-wiring stock
TFHEpp NAND DAG bound to **3,000 distinct gates** at $1/82$ and $1/84$
turn (2,997 at $1/85$, 2,985 at $1/86$) with joint failure at most
$G/2^{40}$, and **2,941 distinct gates** at $1/77$ (2,938 at $1/78$)
under a single $2^{-40}$ budget, plus a standalone multi-cone covering
corollary (`cone_cover_per77`) certifying arbitrary-size DAGs at
$G/2^{40}$ for $42 \le d \le 77$ whenever every gate's covered ancestor
cone has at most 2,941 distinct gates.

[Counting the switched body and mask together](lean/FormalProof4FHE/docs/PBSCheck.md#following-the-switched-body-and-mask-together)
leaves two possible starting cells per mask in the linked proof.
[Grouping adjacent lowest digits](lean/FormalProof4FHE/docs/PBSCheck.md#counting-adjacent-lowest-digits-together)
saves more than 22 bits in the squared bound for stalled requests.
[Weighting stalls by the number of eliminations](lean/FormalProof4FHE/docs/PBSCheck.md#a-single-weighted-count-of-stalls)
then controls the cost of a lost translation at every later step
without adding randomness or assuming independence of intermediate errors.

[Post-rank low-order elimination](lean/FormalProof4FHE/docs/PBSCheck.md#post-rank-low-order-elimination)
breaks the 5,517 keyswitch-rank ceiling for all low-order grids
$d=1..5$: every unpaid relation of order $\le 32$ (`2048 ∣ q_j`) is
eliminated through 5,837 self-NANDs (`+320` past 5,517), every unpaid
relation of order $\le 16$ (`4096 ∣ q_j`) through 5,975 self-NANDs
(`+458`), and non-half-turn relations of order $\le 16, 8, 4$ through
6,100, 6,422, and 6,780 self-NANDs respectively, while keeping the
full $5,325 \le G \le 2^{40}$ probability bound
$r_{\text{postLow}} + G 2^{-p} + 231/2^{40}$ (`5/2^56` batch charge).

[Coupled quarter-wave order mixing and post-rank chains](lean/FormalProof4FHE/docs/PBSCheck.md#coupled-quarter-wave-order-mixing-and-post-rank-chains)
pairs adjacent dyadic orders on the $4\times4$ grid (`9,601` bits/pair
at 10 occurrences per order and `9,796` bits/pair at 19 occurrences) at
zero extra union-bound cost, and extends the $G/2^{190}+231/2^{40}$
order-band probability reduction past the 5,516-column keyswitch rank
ceiling to all $5,325 \le G \le 2^{40}$ self-NANDs (`< d` represented
orders through 5,892..5,542 gates on grids $d = 7..12$ at threshold 10,
and through 5,924..5,536 gates on grids $d = 7..13$ at threshold 19).

The [one-hundred-twenty-eighth-turn result](lean/FormalProof4FHE/docs/PBSCheck.md#removing-all-one-hundred-twenty-eighth-turn-relations)
removes every unpaid relation on the 128-point grid (`512` dividing
all entries) from the open probability term for 5,325 through 5,517
self-NANDs, while keeping the known charge at $G/2^{190}+231/2^{40}$
at $1/42$ turn. Every relation left in the remaining price sum now has
a coefficient of order at least 256, and a repeated `(Cipher × Bool)`
state on a non-failing prefix certifies the entire infinite self-NAND
orbit under that fixed sample.

The [coefficient-order test](lean/FormalProof4FHE/docs/PBSCheck.md#counting-distinct-coefficient-orders-in-a-shared-key-history)
narrows the remaining probability bound for 5,328 through 5,517
self-NANDs. It tests all nonzero relations, including linear
combinations, on grids of 128 through 65,536 points. For example,
through 5,339 gates a contributing relation on the 128-point grid
can have at most four orders represented ten times after the
first request. The probability of the remaining histories is open.

The [sixty-fourth-turn result](lean/FormalProof4FHE/docs/PBSCheck.md#removing-all-sixty-fourth-turn-relations)
removes every relation of order at most 64 from the open probability
term for 5,325 through 5,517 self-NANDs. The known charge stays at
$G/2^{190}+231/2^{40}$ at $1/42$ turn. For arbitrary fixed wiring,
two weights can now be used together to discard relations at the
same comparison cost of $2^{-47}$.

The [thirty-second-turn result](lean/FormalProof4FHE/docs/PBSCheck.md#removing-all-thirty-second-turn-relations)
reduces the known charge for 5,325 through 5,517 self-NANDs at $1/42$
to $G/2^{190}+231/2^{40}$. Only relations with a coefficient of
order at least 64 can contribute to the remaining comparison
probability. Bounding that probability in general is still open.

For self-NANDs a [mixed-coefficient count](lean/FormalProof4FHE/docs/PBSCheck.md#counting-mixed-coefficients-in-the-actual-order)
bounds a specified relation with two sufficiently frequent coefficients
by $2^{-16291}$ on the existing tape event. The coefficients may
occur in any order. This argument retains every phase transition.

For [self-NANDs](lean/FormalProof4FHE/docs/PBSCheck.md#balanced-parity-relations-for-self-nands)
of length 5,328 through 5,517 the remaining comparison only
counts histories where every nonzero parity relation and its
complement have at least 1,491 positions and at least 5,268
requests provide pivots.

[A new shared-key test](lean/FormalProof4FHE/docs/PBSCheck.md#continuing-after-a-dependent-request)
can use later requests even when an earlier one is dependent.
For a fixed linked program of at least 5,325 gates, the comparison
probability of fewer than 5,268 usable requests is at most
$230/2^{40}$ for the whole program. The remaining probability of
large weighted sums is still open.

For [self-NAND chains through 5,517 gates](lean/FormalProof4FHE/docs/PBSCheck.md#self-nand-chains-and-eighth-turn-relations)
the proof also removes every eighth-turn relation from the remaining
test. It tracks the phase between gates and counts signed digit sums
without assuming independent coefficients. Finer grids remain open.

[The signed shared-key bound through 5,517 linked gates](lean/FormalProof4FHE/docs/PBSCheck.md#removing-all-quarter-turn-relations)
now pays for all dependencies on the quarter-turn grid. The
remaining test concerns longer relations with finer coefficients
and is still open.

[Counting equal-parity pairs](lean/FormalProof4FHE/docs/PBSCheck.md#counting-equal-parity-pairs)
gives explicit bounds on short relations for linked lists in the
comparison experiment. Through $2^{40}$ requests the chance of any
relation on at most 72 positions is at most $2^{-5516}+G2^{-313}$.
The shared-key bound still needs control of larger relations.

[The exact Fourier formula](lean/FormalProof4FHE/docs/PBSCheck.md#how-rounding-suppresses-exact-linear-dependencies)
accounts for every nonzero relation among the signed switch requests.
A verified 13-request example has dependent raw responses, but the
absolute difference on any rounded event is at most $2^{-42}$.

[The first-failure comparison](lean/FormalProof4FHE/docs/PBSCheck.md#charging-only-first-failures-at-uncovered-gates)
retains the signed effects of reusing the switch table. At radii $1/42$,
$1/44$ and $1/48$ a gate can use a joint certificate for its own
dependencies, even in a wider graph. The remaining inequality covers
only gates that lack these certificates.

[The full-record comparison](lean/FormalProof4FHE/docs/PBSCheck.md#comparing-rounded-records-one-column-at-a-time)
has a proved limit. At 8,020 requests, all histories reachable under a
shared switch table together have comparison mass at most $2^{-1380}$.
This distinguishes the two experiments without implying a NAND error.

[Cyclic rotation and signed digit counts](lean/FormalProof4FHE/docs/PBSCheck.md#counting-cyclic-rotations-and-signed-digit-records)
give a fixed-phase frame bound of $229/2048^{631}$ and a
$2^{-2711}$ volume bound per one-neighbor target, including a repeated pair.

[The first 5,272 continuations](lean/FormalProof4FHE/docs/PBSCheck.md#removing-a-block-of-5272-continuations)
now cost at most $311/2^{49}$ as a single block in the self-NAND
comparison. The remaining signed cost at longer lengths is open.

[A 16-bit phase word and a bit](lean/FormalProof4FHE/docs/PBSCheck.md#reducing-the-comparison-to-a-phase-word-and-a-bit)
suffice for the exact comparison recurrence for repeated NAND. The
signed cost of sharing the switch masks remains explicit. The new
sufficient test leaves 28 inequalities beyond the first 5,127 terms.

[Counting the switched body with the angles](lean/FormalProof4FHE/docs/PBSCheck.md#counting-first-frames-with-the-switched-body)
reduces the maximum probability of an initial self-NAND frame from
$2786/N$ to $311/N$ at each fixed key. This nearly ninefold gain
also applies to the sufficient bound for later first failures.

[Backward counting from one shared ring table](lean/FormalProof4FHE/docs/PBSCheck.md#starting-the-backward-search-from-the-shared-ring-table)
bounds the joint failure of a self-NAND chain by $2^{-81}$ through
4,873 gates and $2^{-56}$ through 5,005 at every radius from $1/42$
through $1/55$. The all-depth test can omit the first 5,000 layers
of states leading to a failure. The signed count farther back is open.

[The full chronological test has a ceiling](lean/FormalProof4FHE/docs/PBSCheck.md#a-ceiling-for-four-discarded-bit-shifts)
of 6,895 passing positions. Every longer self-NAND chain fails that
test somewhere, including on fully correct executions. The first-miss
probability at uncovered positions remains the quantity of interest.

[A 29-gate feedback example](lean/FormalProof4FHE/docs/PBSCheck.md#dependent-feedback-on-a-repeated-bootstrap-output)
proves that the discarded-bit test can cover a dependent request on
two copies of an earlier bootstrap output. The proof gives a positive
probability of reaching this class under the ordinary stock input law.

[A reachable 14-gate example](lean/FormalProof4FHE/docs/PBSCheck.md#a-reachable-dependent-history)
passes the discarded-bit test even though the final exact response is
determined by the first 13. This separates the two proof techniques on
a positive-probability set of ordinary encrypted inputs.

[A two-sided bound for arbitrary fixed NAND circuits](lean/FormalProof4FHE/docs/PBSCheck.md#first-misses-covered-by-changes-to-earlier-low-bits)
isolates the mass $R$ of first radius misses outside a test on the gate
and its operand producers, after the input and key guards. With two
earlier cells chosen from the realized history and $G\le2^{40}$, the
failure probability is between $R$ and $R+G2^{-r}$, with $r=88,82,46$
at radii $1/42,1/44,1/48$. Bounding $R$ for unrestricted circuits
remains open.

[Using the four discarded bits of earlier responses](lean/FormalProof4FHE/docs/PBSCheck.md#using-the-four-discarded-bits-of-earlier-responses)
bounds nonnegative tests of the next switched mask on histories
passing a stride-16 test by $1+2048n$ times the uniform average
after $n$ operations. The comparison uses the original switch
table and preserves the earlier rounded angles exactly.

[Two-step counting for every starting pair](lean/FormalProof4FHE/docs/PBSCheck.md#two-step-counting-with-equal-opposite-and-inactive-requests)
uses the same key on both paths. It bounds the scaled collision
probability by $2^{45}$ after charging at most $2^{-1238}$ for an
excluded uniform start. This gives a bound of $2^{-82}$ on the
third first-hit layer at radius $1/42$ and $2^{-57}$ at $1/48$.
The proof does not yet give an all-length bound.

[Two successive shared-key rotations](lean/FormalProof4FHE/docs/PBSCheck.md#two-successive-rotations-from-nonproportional-requests)
have a joint probability at most $2^{-6897}$ of matching the final
angles and starting with two nonzero, nonproportional requests. Both
requests can use all the ring masks. Equal and opposite requests
need a separate count.

[Comparing two switch requests under a common ring tape](lean/FormalProof4FHE/docs/PBSCheck.md#comparing-two-translated-switch-requests)
bounds the fraction matching a translated query and mask prefix
within 64 low-word units by $2^{-6928}$ on average. The translation
can use the whole ring tape. Transferring this count to later
adaptive requests requires a bound on how often each pair occurs.

[One finite test for all lengths](lean/FormalProof4FHE/docs/PBSCheck.md#one-first-visit-test-for-every-prefix)
weights a rotation by the reciprocal of its first visit time after
deducting the cost already paid. It covers all prefixes of a fixed
circuit, including all lengths of a self-NAND chain, conditional on
one weighted overlap inequality for the chosen radius. Establishing
this inequality remains open.

[Counting first visits](lean/FormalProof4FHE/docs/PBSCheck.md#counting-a-rotation-once-across-the-entire-run)
reduces the remaining joint bound to an overlap of sets of rotations.
It allows visits at different times in the two counting indices.
The first 5,207 linked gates cost at most $7/2^{40}$ at each of
$1/42,1/44,1/48$. A uniform bound on the overlap beyond the
verified lengths is open.

[Counting magnitude-two slots first](lean/FormalProof4FHE/docs/PBSCheck.md#counting-magnitude-two-slots-first)
certifies 5,239 linked NANDs at $1/83$ turn or 5,228 at $1/86$ with
$G/2^{40}$ joint failure. With one $2^{-40}$ budget, it covers
5,197 at $1/76$ or 5,190 at $1/78$. A linked gate can use the
preceding result twice. The proof bounds pairs of stalls in the
switching calculation while keeping all prior requests and the shared
key correlations.

[A branching prefix](lean/FormalProof4FHE/docs/PBSCheck.md#branching-prefixes-and-linked-continuations)
of 2,048 arbitrary NANDs may be followed by gates reading the
previous output, up to 5,196 gates in all at $1/82$ turn and
$G/2^{40}$ joint failure. Duplicate pairs are allowed. With
1,994 arbitrary gates at the start, a single $2^{-40}$ budget
covers 5,127 total gates at $1/78$. The numbered checker finds
the prefix from the wire list.

[The arbitrary wiring theorem](lean/FormalProof4FHE/docs/PBSCheck.md#counting-the-difference-of-two-probes)
covers 2,466 distinct NANDs at $1/80$ turn or 2,452 at $1/86$ with
$G/2^{40}$ joint failure. At $1/77$ it covers 2,420 distinct NANDs
with a single $2^{-40}$ budget. All use the original shared key
and include fan-out, reconvergence and repeated operands.

[The linked-chain theorem](lean/FormalProof4FHE/docs/PBSCheck.md#counting-the-last-unequal-gadget-row)
covers 5,196 NANDs at $1/82$ turn or 5,180 at $1/86$, each with
$G/2^{40}$ joint failure. It also covers 5,136 gates at $1/76$ with
one joint $2^{-40}$ budget. At $1/42$ the first 5,176 gates use
at most $284/2^{40}$. Proving the remaining sum small enough for
every longer chain still requires a shared-key concentration bound.

[Lean also certifies](lean/FormalProof4FHE/docs/PBSCheck.md#removing-certified-gates-from-the-remaining-sum)
arbitrary wiring through 2,299 distinct NANDs at $1/80$ turn and
$G/2^{40}$ joint failure. A prefix of up to 1,912 distinct pairs
can be extended to 5,176 gates at $1/69$ if every later gate reads
the previous result. At $1/42$ the unresolved sum now omits every
certified prefix and every individually certified gate.

For a fixed NAND circuit of any depth, [the rotation counts](lean/FormalProof4FHE/docs/PBSCheck.md#counting-only-the-current-rotation-frame)
give a two-sided estimate from the actual shared-key execution.
At 1/42 turn the difference can be bounded by $G/2^{62}$ for
$G$ instructions. Proving the remaining excess small enough for every
circuit is open. A sufficient alternative counts how often two copies
of the entire experiment reach the same rotation data.

[The shared-key checker](lean/FormalProof4FHE/docs/PBSCheck.md#a-tighter-radius-for-shared-key-circuits)
certifies a strict radius of $1/86$ turn at $G/2^{40}$ jointly for
**every fixed circuit of depth at most twelve**, or for up to 2,452
distinct NANDs at arbitrary depth. The linked estimate covers 5,180
NANDs. All use one conventional evaluation key. At $1/79$ one
$2^{-40}$ budget covers 1,974 arbitrarily wired NANDs.
At $1/83$ it covers the 18-NAND two-bit adder.
[The digit-energy calculation](lean/FormalProof4FHE/docs/PBSCheck.md#shared-key-nand-certificates-through-186-turn)
uses both the mask and body digits in the CMUX error bound.

[Lean's shared-key circuit bounds](lean/FormalProof4FHE/docs/PBSCheck.md#tighter-shared-key-nand-bounds-through-182-turn)
reach $1/82$ turn at $G/2^{40}$ jointly through 1,356 distinct
arbitrarily wired NANDs or 5,171 linked NANDs. For any total length
$L$, $L/2^{40}$ suffices at that radius if each gate and its
ancestors use at most 1,356 distinct requests. One $2^{-40}$ budget
covers all 1,356 arbitrarily wired NANDs at $1/76$ and the
18-NAND two-bit adder at $1/79$. Longer dependent histories
remain open.

[Every fixed NAND circuit of depth at most twelve](lean/FormalProof4FHE/docs/PBSCheck.md#depth-twelve-without-a-width-restriction)
has joint failure at most $G/2^{41}$ at $1/72$ turn or $G/2^{45}$
at $1/69$, for $G$ distinct NANDs. No width limit applies. Primary
wires are reordered only in the counting proof. The actual execution
uses the same inputs, masks and shared key.

[Reordering repeated expressions](lean/FormalProof4FHE/docs/PBSCheck.md#reordering-a-shared-expression-before-counting)
certifies every fixed NAND circuit up to depth eleven, regardless of
width or fan-out. With $G$ distinct NANDs the joint failure bound is
$G/2^{147}$ at $1/48$ turn and $G/2^{40}$ at $1/72$. The same proof
also covers deeper circuits satisfying two expression size tests.

[Comparing two earlier neighbors](lean/FormalProof4FHE/docs/PBSCheck.md#comparing-two-earlier-neighbors-on-one-ring-tape)
extends arbitrary wiring to 2,297 distinct NANDs at $1/72$ turn
with joint failure at most $G/2^{40}$ for $G$ distinct NANDs.
At $1/55$ turn up to 2,254 distinct NANDs share **one** $2^{-40}$
budget. The proof accounts for a self-pair separately and retains
the same ring tape in both neighbor comparisons.

[Charging one gate at a time](lean/FormalProof4FHE/docs/PBSCheck.md#charging-only-the-requested-outputs)
certifies arbitrary wiring through 1,989 distinct NANDs with joint failure
at most $G/2^{40}$ at $1/72$ turn. One $2^{-40}$ budget covers 1,957
distinct NANDs at $1/55$. For circuits of any length $L$, the bound
is $L/2^{40}$ at $1/72$ when each gate and its ancestors use at most
1,962 distinct NANDs. Every test uses the same evaluation key throughout.

[Arbitrary NAND wiring under a single key](lean/FormalProof4FHE/docs/PBSCheck.md#bounding-the-first-failure-on-the-whole-graph)
is certified through 1,404 distinct gates at $1/72$ turn and $G/2^{40}$
joint failure, or 1,385 at $1/55$ with a single $2^{-40}$ budget.
Depth at most ten permits arbitrary fan-out and total length $L$ at
$1/48$ with joint failure at most $L/2^{137}$. At unrestricted depth
the bound still includes failures reached after losing a unit pivot
in the switch requests.

[Long branches and joins](lean/FormalProof4FHE/docs/PBSCheck.md#long-branches-and-joins)
pass a separate test on the operand pairs. It certifies up to 5,117
NANDs at $1/55$ with joint failure at most $2^{-40}$, including a
5,116-gate XOR example with two branches sharing a NAND output.

[Linked programs under one key](lean/FormalProof4FHE/docs/PBSCheck.md#sharper-bounds-for-linked-suffixes)
have joint failure at most $G/2^{190}$ through 4,379 NANDs at $1/42$
turn, $G/2^{184}$ through 4,409 at $1/44$, and $G/2^{148}$ through
4,583 at $1/48$. The same operand may be used twice. The last 5,000
linked corrections in an arbitrary program contribute at most
$2^{-61}$ in absolute value. The earlier corrections include the
effect of the entire suffix.

[The arbitrary-circuit decomposition](lean/FormalProof4FHE/docs/PBSCheck.md#one-switch-response-in-arbitrary-nand-circuits)
bounds the joint failure probability between a signed shared-key term
$C$ and $C+G/2^{190}$ at $1/42$ turn, or $C+G/2^{148}$ at $1/48$.
It handles arbitrary fixed wiring, repeated operands and fan-out.
Bounding $C$ for long dependent histories remains open.

[Conditioning on one switch response](lean/FormalProof4FHE/docs/PBSCheck.md#conditioning-on-one-switch-response)
gives an exact decomposition for self-NANDs. After integrating the
primary draw, the first rotation state is independent of the switch-mask
table. The later shared-key contribution is a signed sum of changes in
future failure probabilities. A sufficient test at 28 endpoints remains
open. No independence of later ciphertexts or intermediate noise is used.

[The long-chain tests](lean/FormalProof4FHE/docs/PBSCheck.md#removing-the-first-5000-steps-from-the-long-chain-tests)
now account for the first 5,103 response terms from primitive sampling.
A separate sufficient condition involves only states whose first failure
is more than 5,000 transitions away. Its signed predecessor count remains
unproved.

[The self-NAND window comparison](lean/FormalProof4FHE/docs/PBSCheck.md#comparing-two-actual-prefixes-under-one-key)
uses the actual first and later frame distributions. At any denominator
from 42 through 69, 448 signed inequalities suffice to obtain the joint
bound at all lengths. A finer version brings the sufficient and necessary
thresholds within a factor of $43/42$. Those inequalities remain open.

[Finite sampling certificates](lean/FormalProof4FHE/docs/PBSCheck.md#counting-failures-for-finite-primitive-draws)
are available for both circuit commands. With `--tfhepp-proof --masses FILE`,
Lean checks the exact integer weights and exports a bound on the
**number of failing tuples** among all possible primitive draws.
This assumes a uniform tuple and does not verify the C++ sampler.

[The arbitrary-wiring certificate](lean/FormalProof4FHE/docs/PBSCheck.md#arbitrary-wiring-through-1356-distinct-gates)
covers 1,356 distinct NANDs, including repeated operands and reconvergent
branches. A single $2^{-40}$ budget covers all outputs at $1/71$ turn.
At $1/76$ turn the joint bound is $G/2^{41}$ for $G$ distinct gates,
or $L/2^{41}$ for any length $L$ when each gate and its ancestors
use at most 1,356 distinct gates.

[The sharper signed-digit count](lean/FormalProof4FHE/docs/PBSCheck.md#linked-gates-through-5176-requests)
gives $G/2^{40}$ through 5,173 linked NANDs at $1/76$ turn or
5,176 at $1/75$. These bounds apply to all outputs jointly, with
one shared key and repeated operands allowed. The separate local
bound at $1/76$ covers every gate through position 5,113.

[Verified shared-key NAND bounds at $1/76$ turn](lean/FormalProof4FHE/docs/PBSCheck.md#shared-key-nand-certificates-at-176-turn)
give $G/2^{41}$ for $G\le960$ distinct gates with arbitrary wiring
or $G\le4933$ linked gates. A single $2^{-40}$ budget covers 960
arbitrarily wired gates at $1/71$ and 4,933 linked gates at $1/70$.
The [two-bit adder](lean/FormalProof4FHE/TFHE/PBSRMSExamples.lean)
has a joint $2^{-40}$ certificate at $1/74$ for all 18 NANDs.

[The first-failure calculation](lean/FormalProof4FHE/docs/PBSCheck.md#working-backward-from-the-first-failure)
excludes all safe cycles, however many primary draws enter them.
For all lengths of a self-NAND chain a single signed count over
predecessors of states leading to a later failure remains open.
Lean bounds the first two layers directly from the primitive laws.

[An abstract finite-map counterexample](lean/FormalProof4FHE/docs/PBSCheck.md#why-exact-uniform-marginals-and-one-step-collision-bounds-do-not-suffice)
shows that even exact marginal uniformity at every step and
near-uniform one-step pair collision bounds cannot justify the
missing long-time estimate. The example uses an artificial transition.
TFHEpp correctness at arbitrary depth remains open.

[First mergers under one evaluation key](lean/FormalProof4FHE/docs/PBSCheck.md#first-mergers-in-a-self-nand-chain)
give another arbitrary-depth self-NAND bound. Lean derives the entry
probability and reference gate estimates from the primitive draws.
The outstanding quantity counts when two primary inputs with the
same bit first reach equal rotation states under that key.

Lean also [bounds the first such transition](lean/FormalProof4FHE/docs/PBSCheck.md#removing-the-first-transition-from-the-merger-budget)
using the same switch masks and ring polynomials in the two runs.
Later first mergers still need a general bound.

[Preserving both primary responses](lean/FormalProof4FHE/docs/PBSCheck.md#preserving-both-primary-responses)
reduces the first scaled merger cost to 8,357. For a self-NAND chain of
$g+2$ gates this leaves a sufficient allowance of $29981+21624g$ for
the weighted sum of later mergers at $1/48$ turn.

For [two fixed rotation states](lean/FormalProof4FHE/docs/PBSCheck.md#accounting-for-the-actual-errors-of-two-previous-rotations)
the address risk with accurate operands and an active request is at most
$1081/2^{200}$, or $545/2^{200}$ for a repeated operand, on nonzero
level-1 keys. Transferring this calculation to states selected by a
long shared-key computation remains a separate step.

[Charging excess state mass once](lean/FormalProof4FHE/docs/PBSCheck.md#charging-excess-state-mass-once-in-a-self-nand-chain)
weakens the sufficient terminal coincidence test for all self-NAND
chain lengths to $2^{-6813}$ at $1/42$ turn, or $2^{-6867}$ at
$1/48$. The more general excess test also tolerates some unusually
large state classes. The long-time bounds remain open.

[Combining both costs at the sampled secret weights](lean/FormalProof4FHE/docs/PBSCheck.md#averaging-the-address-and-rotation-costs-on-the-same-secret)
sharpens these address bounds to $2^{-236}$ for two fixed states
and $2^{-237}$ for a repeated state. Including the zero-request and
rotation costs gives $2^{-197}$ at $1/42$ on the uniform reference
states. The corresponding bound at $1/48$ is $2^{-143}$.

The [tunable signed moment](lean/FormalProof4FHE/docs/PBSCheck.md#choosing-the-signed-moment-and-energy-cutoff-together)
reduces the reference rotation risk to $2^{-183}$ at $1/42$ turn,
$2^{-163}$ at $1/44$ and $2^{-132}$ at $1/48$. The cutoff covers both
mask and body at all three digit levels.

Two [alternative sufficient conditions for all self-NAND chain lengths](lean/FormalProof4FHE/docs/PBSCheck.md#two-sufficient-merger-estimates-for-all-chain-lengths)
now use the tighter costs. At $1/48$ one can allow an average scaled
cost of 8,191 for later first mergers. Proving this cost or the
alternative terminal coincidence estimate remains open.

[A one-step count for arbitrary prior states](lean/FormalProof4FHE/docs/PBSCheck.md#a-one-step-count-for-arbitrary-prior-states)
bounds the probability of coincidence after a shared-key self-NAND
transition from two uniformly counted frames by $6964/N$, for $N$
possible frames. This gives a recurrence for the excess of the
actual state distribution even when earlier responses are dependent.

[Clipping both branches before their shared NAND](lean/FormalProof4FHE/docs/PBSCheck.md#sharing-the-excess-budget-across-both-branches-and-the-join)
charges the excess once per branch, even when measuring failures on
all earlier gates. For two self-NANDs on each of two separately
encrypted inputs followed by a NAND, the joint bound is $2^{-56}$
at $1/42$ and $3/2^{40}$ at $1/48$.

[Joining NAND branches under a shared key](lean/FormalProof4FHE/docs/PBSCheck.md#joining-two-arms-under-one-key)
gives separate sufficient collision tests for the two branches.
Two self-NANDs on each of two encrypted bits and one final NAND meet
a joint bound of 2⁻⁵¹ at 1/42 turn, or 2⁻⁴⁴ at 1/44 turn. The longer
branch tests remain conditional.

[Using polynomial energies in the FFT estimate](lean/FormalProof4FHE/docs/PBSCheck.md#bounding-the-sum-of-cmux-errors-by-polynomial-energy)
reduces the total mask rounding allowance over 630 steps from
8,190 to 3,200 word units on the retained paths. The additional
mask-table exception costs at most $2^{-896}$ once per key.

[Grouping earlier mask relations](lean/FormalProof4FHE/docs/PBSCheck.md#grouping-relations-for-arbitrary-nand-wiring)
covers 960 distinct NANDs with arbitrary wiring under one key.
At $1/67$ turn the joint bound for all 960 is $2^{-41}$.
An unrestricted-width circuit with at most 960 distinct NANDs in
each output's ancestry, including the output, has joint bound
$L/2^{41}$ at $1/72$ for $L$ gates.

[Verified stock NAND renewal at $1/72$ turn](lean/FormalProof4FHE/docs/PBSCheck.md#thirteen-unit-cmux-bound-and-172-renewal)
bounds any failure among $G$ outputs by $G/2^{41}$ through 960 distinct
gates with arbitrary wiring or 4,933 linked gates. The maximum absolute word error on success is 59,652,323.
One $2^{-41}$ budget covers all 4,933 linked outputs at $1/66$.
The proof tightens the finite CMUX error to 13 word units and averages
over the actual shared secret weights.

[One joint budget](lean/FormalProof4FHE/docs/PBSCheck.md#one-joint-budget-for-linked-and-arbitrarily-wired-nands)
of $2^{-40}$ covers every gate of a 4,933-step linked NAND program
at $1/61$ turn. With arbitrary wiring it covers 596 distinct gates at
$1/61$ or 595 at $1/62$. Repeated operands use the same ciphertext
and all calls share the original key.

[Pooling first visits](lean/FormalProof4FHE/docs/PBSCheck.md#pooling-first-visits-at-arbitrary-depth)
reduces arbitrary-depth renewal to two explicit frequency bounds on
the original primitive experiment. The comparison only counts the first
use of each intended-bit and rotation-code pair. The general bounds
remain open.

[The signed address bound](lean/FormalProof4FHE/docs/PBSCheck.md#joint-signed-address-check)
retains the phase change modulo one and the exact signed sum of the
discarded bits. For two inputs within $1/42$ turn its reference alert
probability is at most $2^{-118}$. The adaptive comparison cost is explicit.

[The last rotation request](lean/FormalProof4FHE/docs/PBSCheck.md#comparing-the-last-rotation-request)
has a verified reference tail of $2^{-123}$ at $1/42$ turn and $2^{-95}$
at $1/48$. Using these for unrestricted circuits still requires a bound
on how much shared-key reuse changes the distribution of that request,
as well as an address bound.

[Arbitrary wiring through 604 NAND gates](lean/FormalProof4FHE/docs/PBSCheck.md#arbitrary-wiring-through-604-distinct-gates)
uses one shared key. For each fixed program and input pattern the
probability of any incorrect gate bit or phase error outside a strict
$1/66$ turn is at most $G/2^{40}$ for $G$ gates. This includes repeated
operands, fan-out and reconvergence. An 18-gate two-bit adder with
carry has a checked arithmetic specification and a **single** $2^{-40}$
budget over its entire execution at $1/64$ turn. No independence between
intermediate coefficients is required.

[Reconvergent NAND circuits](lean/FormalProof4FHE/docs/PBSCheck.md#reconvergence-through-a-shared-output)
include the standard four-NAND XOR on two primary inputs and a
four-gate circuit reusing a single input. A single $2^{-40}$ budget
covers all four outputs at a strict radius of $1/65$ turn in each
case. Lean proves the XOR truth table as well. These results cover
reconvergence after the first NAND without fresh masks or extra
encryptions.

The [mask comparison](lean/FormalProof4FHE/docs/PBSCheck.md#counting-mask-patterns-on-the-actual-shared-table)
uses two executions with the same ring table to bound the probability
of adaptive signed digit patterns. The proof requires no independence
between coefficients of a bootstrapped ciphertext.

[Signed digit counting](lean/FormalProof4FHE/docs/PBSCheck.md#signed-digits-through-4933-gates)
extends conventional stock NAND to **4,933 linked gates** at a
strict radius of **1/66 turn**. The probability of any wrong bit or
word error above 65,075,262 across all $G$ outputs is at most
$G/2^{40}$. The same programs have bounds of $G/2^{41}$ at $1/65$,
$G/2^{42}$ at $1/64$ and $G/2^{43}$ at $1/61$. Repeated operands
and shared evaluation-key errors are covered.

The [signed body and mask proof](lean/FormalProof4FHE/docs/PBSCheck.md#joint-row-mask-and-body-error)
gives a strict radius of `1/66` turn through 2,512 linked NANDs,
`1/65` through 2,513 and `1/64` through 2,514. A linked gate reads
the immediately preceding output and any register, including itself.
One shared evaluation key suffices. The joint risk for all gate
outputs is at most `G / 2^40`. The proof averages over the shared
secret bits directly and retains the realized gadget digits.

The [gadget-energy certificate](lean/FormalProof4FHE/docs/PBSCheck.md#gadget-energy-with-64-offsets-per-digit)
bounds the total squared digit norm by 1,345,680,000 for each linked
gate through 2,480, except with probability at most $2^{-61}$ per
gate. This covers both mask and body polynomials at all three levels
and includes wrong lookup addresses.

The [limits of full-history conditioning](lean/FormalProof4FHE/docs/PBSCheck.md#how-long-can-full-history-conditioning-work)
are also formalized. No more than 6,304 full-history stride-four
shifts can pass. Lean separately bounds how long near-uniform
conditional angle vectors can persist. Neither limit gives a lower
bound on the probability of incorrect decryption.

The [branching NAND checker](lean/FormalProof4FHE/docs/PBSCheck.md#signed-shifts-on-branching-programs)
combines the signed-shift estimate with the earlier circuit tests.
It checks each gate or its reduced ancestor program, with a sufficient
wiring condition through 2,502 gates per reduced program and no global
width bound. For rejected programs Lean isolates three possible kinds
of first failure under the original shared-key sampling law.

The [two-operand renewal theorem](lean/FormalProof4FHE/docs/PBSCheck.md#two-bootstrapped-operands-through-2514-gates)
certifies strict `1/55` turn and joint risk `G / 2^40` through
2,514 gates whenever each gate after the first reads the latest
output. Its second operand may be any register. The local
`2^-40` bound with both operands inside `1/55` holds through gate
2,502. Lean checks the all-self and two-latest-register chains.

The [signed switching proof](lean/FormalProof4FHE/docs/PBSCheck.md#signed-switching-patterns-through-2513-self-nands)
extends conventional self-NAND chains using a single shared key.
At strict `1/48` turn it gives the local `2^-40` guarantee through
2,502 gates. The joint probability of any miss is at most
`G / 2^40` through 2,513 gates. The proof counts signed digit
patterns even when earlier queries are linearly dependent.

The [primary-pair proof](lean/FormalProof4FHE/docs/PBSCheck.md#cycles-among-primary-pairs)
handles cycles in an initial block of distinct encrypted input
pairs. One `2^-50` translation-loss term covers the block through
1,094 pairs. The eleven-gate circuit using all six unordered pairs
on three inputs passes at `1/55` turn within one `2^-40` budget.

The [operand path check](lean/FormalProof4FHE/docs/PBSCheck.md#following-the-two-operands)
allows dependent queries outside the paths used to certify each
NAND and its operands. It extends the `1/55` guarantee to a
six-gate example containing all three pairwise NANDs of three
inputs. The six outputs together fit one `2^-40` budget.

The [stock NAND circuit check](lean/FormalProof4FHE/docs/PBSCheck.md#stock-circuits-at-155-turn)
certifies correct decoding and a signed phase error of at most
78,090,314 word units modulo `2^32` at every gate. This is exactly
strict `1/55` turn. The joint risk is at most `G / 2^40` for any
width if each reduced ancestor list passes the branching check
through 847 gates. A direct branching check gives `G / 2^42`.
The nine-gate reconvergent example fits one `2^-40` budget.

The [joint signed error estimate](lean/FormalProof4FHE/docs/PBSCheck.md#joint-concentration-at-155-turn)
tightens stock NAND renewal to `1/55` turn with a `2^-40` local
budget. The two input radii may each be below `1/42`. The proof
applies when the branching check passes through the selected gate,
or on its reduced ancestor list, with at most 847 entries.
It combines row error and gadget rounding under the original key
draw and accounts for the shared secret weights.

The [per-gate ancestry check](lean/FormalProof4FHE/docs/PBSCheck.md#checking-each-gate-by-its-ancestors)
allows arbitrary circuit width. For every gate, it proves the
`2^-40` local bound at radius `1/48` if the gate is shallow or its
reduced ancestor list passes the branching test through 847 gates.
Lean checks that pruning unrelated instructions and sharing repeated
NANDs in either operand order preserve the actual ciphertexts.
The joint bound covers all reads and outputs. An integer cost of at
most 959 for an accepted circuit fits one `2^-40` budget.

For [branching circuits through 847 gates](lean/FormalProof4FHE/docs/PBSCheck.md#branching-circuits-through-847-gates),
the same `G / 2^43` bound at radius `1/48` holds if each gate is the
first reader of at least one of its operands. The second operand can
be reused. The Lean wiring check covers a seven-gate example with
shared inputs, reconvergence and a repeated final operand.

For [linked stock NAND circuits](lean/FormalProof4FHE/docs/PBSCheck.md#linked-nand-circuits-through-847-gates),
Lean proves a strict `1/48` radius and joint failure at most `G / 2^43`
through 847 gates, with one evaluation key. Each gate after the first
reads the preceding output and any available register, including
another copy of that output. Each gate has a `2^-40` local renewal
guarantee. Through 29 gates the entire computation fits a single
`2^-40` budget. For longer self-NAND chains the open probability
term starts at gate 848.

For [two layers with arbitrary fan-out](lean/FormalProof4FHE/docs/PBSCheck.md#two-layers-with-arbitrary-fan-out),
Lean proves a joint `G / 2^43` bound for all operand reads and gate
outputs at radius `1/48`. All gates share the same evaluation key.
This includes repeated wires and reconvergent paths with shared inputs.
Up to 23 gates fit inside one `2^-40` budget. The output check includes
correct decoding and an absolute error at most 89,478,485 modulo
`2^32` around the intended center.

The [aggregate energy proof](lean/FormalProof4FHE/docs/PBSCheck.md#a-148-turn-guarantee-for-four-repeated-nands)
certifies the input and all four successive self-NAND outputs at a strict
`1/48`-turn radius with joint failure probability at most `5 / 2^44`.
The same key and ciphertexts are reused. For arbitrary wiring the
corresponding bound is `2^-44 + 2^-630 + I * 2^-80 + G * 2^-45` plus the
probability of a first failure outside the translation tests, where
`I` is the number of primary inputs. This stronger radius uses exact
secret-weight counts and a bound on total squared gadget digits over all
630 rounds for both mask and body.

For [five successive self-NANDs](lean/FormalProof4FHE/docs/PBSCheck.md#five-successive-repeated-nands),
the joint failure probability at radius `1/48` is at most
`11651 / 2^54 < 2^-40`. The fifth step uses signed switch rows
modulo eight and a translation in steps of four. For chains of length
`d+5`, the bound is `(11651 + 4608*d) / 2^54` plus a remaining
probability starting at gate six.

For [three repeated NANDs](lean/FormalProof4FHE/docs/PBSCheck.md#third-repeated-nand-under-the-same-key)
starting with one encrypted bit, Lean proves a single `2^-40` failure
budget for the input and all three outputs at radius `1/42`. Each gate
reads the same operand twice. All three gates use one shared key.
The proof bounds the earlier parent-mask remainder using a parity
constraint on the difference of two shared-table ring masks.
For [four repeated NANDs](lean/FormalProof4FHE/docs/PBSCheck.md#four-successive-repeated-nands)
the earlier `1/42` proof gives a joint bound of `3 / 2^41`. A three-way dependence forces one query
to have at least 920 zero switch digits, an event bounded by translating
the existing ring masks.
For [longer chains](lean/FormalProof4FHE/docs/PBSCheck.md#continuing-a-certified-prefix)
the earlier `1/42` bound leaves a remaining event starting at gate five. For general circuits with
`F` instructions reading earlier outputs, the `1/42` counting bound is
`(1025 + 4922*G + 9842*F) / 2^54` plus the unresolved probability.

For [three conventional NANDs](lean/FormalProof4FHE/docs/PBSCheck.md#three-conventional-nands-with-one-key),
Lean bounds each child at `2^-41` with radius `1/44` under a single shared key.
The parent renews at radius `1/42` with failure budget `2^-40`, including
when it uses the same child twice. This counts parent failures with
in-budget inputs under the full primitive draw. The all-zero switch-digit
event costs at most `2^-68`. Including inherited failures, Lean bounds
the probability of a wrong final bit or missed radius by `2^-39`.

[Arbitrary-depth continuation](lean/FormalProof4FHE/docs/PBSCheck.md#continuing-a-conventional-nand-circuit-at-arbitrary-depth)
allows either parent output to feed a chain of NANDs under that same key.
Each later gate takes the previous output and one fresh input encryption.
The joint bound is `D * 2^-40` for all `D` used gates, counting a repeated
child once. No extra encryption of zero is needed.

For the [Gaussian variance model](lean/FormalProof4FHE/docs/PBSCheck.md#gaussian-variance-checker),
run `scripts/pbs-check --proof normal tfhepp 40 fresh`. The stock
parameters pass under explicit Gaussian tail assumptions for the address
and output errors. The default adds zero FFT variance and reserves zero
bias. These assumptions need separate justification for TFHEpp.

## Running the Python scripts

Most legacy scripts under `python/` require SageMath and the lattice-estimator.
The newer BFV, CLPX, and GL noise estimators also run with ordinary Python.
An Apptainer (Singularity) container definition is provided for a reproducible
Sage environment.

The scalar TFHE → BFV multiplication → TFHE circuit has a standalone
conditional whole-run error analysis:

```sh
python3 python/BFVswitch.py --products 256 --failure-bits 40
python3 python/BFVswitch.py --operand-bits 9 --products 256 --failure-bits 40
python3 python/BFVswitch.py --operand-bits 16 --tune-16bit --products 256 --failure-bits 40
python3 -m unittest discover -s python -p test_bfv_switch.py -v
sage -python python/estimates/bfv_switch_security.py --output /tmp/bfv-switch-security.json
```

The error report explicitly assumes primitive sub-Gaussian tails and FFT
rounding envelopes; it is not an unconditional proof. See the companion
`TFHEpp/docs/BFVSchemeSwitching.md` for the circuit, measurements, and assumptions.
`--operand-bits` models wider scalar profiles with a full double-width product.
The original fixed profile meets the conditional target through 9-bit operands,
not at 10 bits or above. Width 16 now selects a separate N=8192 profile with a
paired two-bit forward conversion. The conditional whole-256-product bound
is approximately 2^-83.9. `--bitwise-forward` models the previous tuned circuit
(approximately 2^-54.3); `--tune-16bit` reproduces its original bounded,
bitwise-forward parameter search. Neither option changes compiled C++ code.
`--legacy-profile` reproduces the old
untuned width-16 failure. An experimental correctness pass is not a failure bound.

### Narrow CKKS parameter tuning

The ePrint 2026/2119 narrow CKKS DD port is tuned here. Its average-case
refresh screen uses the existing GL estimator's variance arithmetic:

```sh
python3 python/narrowCKKSnoise.py --n 512
python3 python/narrowCKKSnoise.py --search --max-key-modulus 218
python3 -m unittest discover -s python -p test_narrow_ckks_noise.py -v
sage -python python/estimates/narrow_ckks_security.py --output /tmp/narrow-security.json
```

The retuned N16384 CPU profile is qualified in
[`narrow_ckks_ll14_retuned_dense_security.json`](python/estimates/narrow_ckks_ll14_retuned_dense_security.json).
It uses continuous sigma 32768 for q440 selectors, sigma 4096 for q433 DD
and q435 native automorphisms, and native primary digits of 32 bits.
The weakest dense classical estimates are 129.30/130.08/130.65 bits under
MATZOV (selectors/native/DD), and 131.62/132.37/133.07 under BDGL16.
The MATZOV sparse proxy is 143.81 bits. Exact rotation event counts across
several guessing dimensions and layouts, with an optimistic union-success
bound and dictionary size assumption, reached 129.09 bits in the tested grids.
These are model-dependent screens; the exact error PMF, scalar GSA,
structured-RLWE and circular/KDM assumptions remain explicit in the report.
No result is a security certificate or a global attack lower bound.

All three real functional evaluations (GeLU, Tanh and Sigmoid) and their
following multiplications pass the original accuracy gates, confirmed by
independent integer decoding. Sampled residual checks verify the actual
saved key noise. The TFHEpp `ckks_narrow_ll14_retuned_*` setup/replay targets
use distinct archive profiles, reject historical weak keys, and reuse saved
keys and input between evaluations. Historical weak public key material is
not upgraded by this profile.

```sh
sage -python python/estimates/narrow_ckks_security.py --case dd_ll14_native_automorphism_keys --case dd_ll14_direct_dd_master --noise-stddev 4095.6010789816987 --cost-model MATZOV --max-beta 4096 --output /tmp/retuned-dense.json
sage -python python/estimates/narrow_ckks_security.py --case dd_ll14_basis_direct_selectors --noise-stddev 32767.601060377354 --cost-model MATZOV --max-beta 4096 --output /tmp/retuned-selectors.json
python3 python/estimates/narrow_ckks_block_ring_optimistic.py --self-test
sage -python python/estimates/narrow_ckks_block_ring_optimistic.py --estimator python/lattice-estimator --output /tmp/retuned-structured.json
```

`narrow_ckks_block_ring_optimistic.py` computes exact event masses and signed
supports for every ring rotation, grouping equivalent block-count geometries.
Its exhaustive small-ring test checks the counts against signed secret
projections. It compares rotation-labelled support with the largest individual
rotation support, an optimistic lower bound on dictionary union size. The
latter is a sensitivity calculation and does not demonstrate a feasible attack.
Full commands, grids, hashes and source revisions are retained in the report.

The historical low-noise retained-cache CPU profile is assessed in
[`narrow_ckks_current_cpu_security.json`](python/estimates/narrow_ckks_current_cpu_security.json).
At N=16384, the weakest classical dense-family estimates are:

| Family | log2(q) | BDGL16 bits | MATZOV bits |
|---|---:|---:|---:|
| Native automorphism keys | 435 | 128.96 | 126.76 |
| DD master | 433 | 129.56 | 127.32 |
| Direct selectors | 440 | 128.97 | 126.79 |

This profile fails the 128-bit screen under MATZOV, the pinned estimator's
default model. The script preserves its historical BDGL16 default; select
`--cost-model MATZOV` explicitly. TFHEpp truncates continuous normal samples
toward zero: configured sigma3.2 gives integer RMS2.828301687834186, and
sigma102.4 gives RMS102.00190833992261. The estimator uses variance-matched
discrete Gaussian proxies, not the exact error distribution.

```sh
sage -python python/estimates/narrow_ckks_security.py --case dd_ll14_native_automorphism_keys --case dd_ll14_direct_dd_master --noise-stddev 2.828301687834186 --cost-model MATZOV --max-beta 4096 --output /tmp/current-dense.json
sage -python python/estimates/narrow_ckks_security.py --case dd_ll14_basis_direct_selectors --noise-stddev 102.00190833992261 --cost-model MATZOV --max-beta 4096 --output /tmp/current-selectors.json
```

The report embeds all generic attack results, bounded structured sensitivities,
commands, pinned revision, source/evidence hashes and regression checks.
The q56 uniform-sparse proxy gives143.89 bits under BDGL16; bounded block/rotation
sensitivities reach137.05 bits under MATZOV. Neither is a security certificate.
The latter reuses geometry-only posterior histograms and recomputes decoding
with `narrow_ckks_block_ring_joint_decode.py --noise-stddev`; omitting that option
preserves the saved profile's noise. Unsearched geometry, decoder correlations,
ring/KDM assumptions and the exact error distribution remain unqualified.
Retune with margin and requalify numerical accuracy and performance before
claiming128-bit security. This assessment generated no keys or inputs and
changed no CKKS parameters.

The noise search uses an average-case BSGS model for S2C and sparse
encapsulation; FFT error and security remain excluded. It follows
TFHEpp's default tensor-rescale-before-relinearization order and
unsuppressed gadget-key noise. Pass `--relinearize-before-rescale` to screen
the explicit DD API that switches the unscaled tensor at the input modulus
then rounds its two-component ciphertext. Both orders exclude FFT error
and have separate DD key levels; it must not inherit SEAL's hybrid-RNS
noise behavior. An empty candidate list means that this bounded search found
no candidate, not an impossibility result. The eight-RMS-plus-sine criterion
is an engineering screen, not a Gaussian tail or whole-run failure proof.
`--auxiliary-switch-bits` screens scale-raised DD automorphisms and a
raised S2C/encapsulation pipeline. It preserves fresh input
noise, includes final division rounding, and reports the largest evaluation
key modulus and structured switch-key modulus. The narrow refresh pipeline
supports this variant through the schedule's optional auxiliary scale. The
screen still excludes FFT error and structured-secret security. Search bounds can be set with
`--min-scale-bits`, `--max-scale-bits`, `--min-plain-bits`, and
`--max-plain-bits`; defaults preserve the earlier search ranges.
The factor screen includes the longest tail-alignment binary rotation chain,
with one division per chain when the auxiliary scale is enabled. Earlier
saved reports predate this term and remain historical measurements/screens.
`python3 python/estimates/narrow_ckks_throughput_candidates.py` screens two
prospective HT schedules with nine retained late-DD multiplications. Their
operands are fresh encryptions of one, preserving the signal amplitude;
the screen includes scale reduction, input/key error, final rounding, and
complex-slot capacity. N=512 encrypted diagnostics in TFHEpp cover nine
retained levels; validation at each configured full ring size is outstanding.
The screen reports selector residency, raw and compact DD-chain storage, and
raw and compact S2C coefficient storage separately. TFHEpp's optional
file-backed selector source loads one group at a time. Its compact DD format
stores balanced secondary digits at their signed integer width; compact S2C
stores checked int64 coefficients and expands one BSGS group for evaluation.
Both preserve the original arithmetic exactly. For HT15, DD-chain storage
drops from about 630 GiB to 5.63 GiB, and S2C coefficient storage from 112 GiB
to 8 GiB. Full-size encrypted validation remains outstanding. Evaluation
keys, derived FFT/NTT caches, and temporary buffers are additional memory;
the selector-only peak is not the whole process's memory budget.
Derived cache payloads are also reported explicitly. The optional bounded
tail-rotation evaluator reuses one binary FFT key across matching batch
columns, applies bits in the original order, and divides the auxiliary lift
once at the end. The C++ storage audit and Python model agree: LL14's six
tail keys occupy 13.5 GiB together or 2.25 GiB one at a time; HT15's nine
occupy about 195.65 GiB together or 21.74 GiB one at a time. Additional
staging is needed for full HT15; full-ring accuracy requires encrypted
validation independently of these storage estimates.
Selector NTT caches can also be generated in chunks. The evaluator retains
modular sums across chunks, then performs inverse NTT, CRT and rounding once
for the complete group. `narrowCKKSnoise.py --selector-chunk-size 40
--batch-columns 2` reports both transient NTT storage and those modular sums.
For HT15, the 40-selector NTT payload is about 1.64 GiB versus 43.4 GiB for
a whole group. Raw selector residency and other evaluation workspaces still
count toward the process budget.
The staged FFT evaluator keeps factor keys during factor extraction, releases
them before preparing the product-tree keys, and releases those before output
conjugation. Its caches belong to the evaluation call; the public setup stays
unchanged. For full HT15, the largest derived-key phase is about 45.01 GiB.
The prospective whole-process envelope is about 109.62 GiB with a 10 GiB
reserve. Small-ring encrypted tests pass; full-size validation is outstanding.

`noiseestimation.narrow_frequency_basis.minimum_positive_frequency_basis`
plans the optional Section 7 construction for degrees 1 through 40. It finds
a smallest positive basis by exhaustive search and returns each frequency's
singleton or two-summand reconstruction. Degree 12 uses four blind rotations;
degree 40 uses nine. The saved `python/estimates/narrow_ckks_frequency_basis.json`
reports the plans. This construction needs one extra multiplication level and
applies complex coefficients after reconstructing the unweighted roots.
TFHEpp implements public ciphertext reconstruction with compact DD keys,
fixed-point weights, and a conjugation key at the resulting output level.
The output scale increases by the coefficient bit count. Gaussian h=31
small-ring series and retained-square tests pass the unchanged 23-bit gate;
full-ring basis validation and parameter qualification remain outstanding.
The N=512, h=31 Gaussian basis path also passes sigmoid, GeLU and windowed
tanh on [-4,4], including complex endpoints and retained DD squares, with
the unchanged 23-bit evaluation/target gates. Its report is in TFHEpp at
`docs/narrow-dd-small-gaussian-basis-fbs.json`.
Run `python3 python/test_narrow_frequency_basis.py` to check coverage,
small-degree minima against enumeration, and complex series reconstruction.

`frequency_basis_schedule_budget` accounts for the extra product level,
increased logical coefficient scale, fixed-point quantization at exact roots,
and retained-square amplitude. It separately checks whether an output or its
square can normalize to the existing refresh input. Saved prospective budgets
are in `python/estimates/narrow_ckks_frequency_basis_budgets.json`; they exclude
noise, FFT accuracy and security. The full-ring 505-bit selector candidate
supports a guarded square but cannot refresh that square. The 536-bit candidate
has the required normalization headroom and needs 640-bit native storage when
including its optional packed key. Neither full-ring candidate is validated.

TFHEpp's `ckks_narrow_benchmark --basis-storage [report.json]` reports the
compiled full-ring 536-bit candidate's payloads. `--small-basis-fbs-file
sigmoid|gelu|tanh|all new-cache-directory [report.json]` checks that candidate at
N=512; `--basis-fbs-file` runs N=32768. These use staged FFT caches, file-backed
selectors and all four or nine positive basis frequencies in each component's
tile. The full candidate's conservative process estimate is 68.58 GiB with a
10 GiB reserve; the proposed virtual-memory cap is 80 GiB. Its selector files
occupy 199.69 GB, so use the workspace's NFS filesystem for full-size runs.
The memory estimate is not measured full-size RSS. All three small-ring checks
pass the 23-bit gates, retained squares and dense-input normalization; another
nonlinear refresh also requires the squared values to fit its message domain.
Four pinned generic dense attacks pass the 128-bit screen (weakest 199.79 bits
at the optional packed modulus 590); sparse-switch proxy estimates are
nonfinite. Structured-secret and circular/KDM security remain unvalidated.

The `all` option generates one public setup and reuses one encrypted input for
all three functions. The separate `--small-lean-basis-fbs-file all` profile
uses 576-bit storage, primary digits of 18 bits and secondary digits of 8 bits;
its selector/root/coefficient scales are 518/47/31 bits. All three N=512
checks pass the same 23-bit gates, squares and dense normalization.
`--lean-basis-storage` reports the full compiled layout; the conservative
process envelope is 41.63 GiB with a proposed 48 GiB virtual-memory cap and
179.72 GB of selector files. The full N=32768 `--lean-basis-fbs-file all` run passed the fixed 23-bit
accuracy gates for all three functions, retained squares, and dense normalization;
it exited successfully and cleaned up its selectors. Security remains unqualified.
Independent layout and level checks are in `test_narrow_frequency_basis.py`;
budget, noise and dense-screen results are saved in
`python/estimates/narrow_ckks_lean_basis_{budget,noise,security}.json`.
The unchanged sparse-switch modulus of 92 bits retains the inconclusive
uniform-sparse proxy result. Generic dense screens at moduli 572 and 523 bits
do not qualify the structured secret or ring and circular/KDM assumptions.

`python/estimates/narrow_ckks_throughput_candidates.py --lean-dd` keeps the
HT level schedules unchanged while screening primary18/secondary8 digits.
Both N=512 HT diagnostics pass all nine retained products after disabling
GNU IPA-ICF for TFHEpp's benchmark target; full-ring checks remain pending.
The independent compiled-layout envelopes are 17.43 GiB for HT14 and
61.06 GiB for HT15, including a 10 GiB runtime reserve.

`python/estimates/narrow_ckks_ll14_fbs_plaintext_candidate.py` screens an LL14
FBS candidate with selector385/rootDelta48/plain37, outputQ108 and optional
packedQ436. It preserves the 437-bit modulus budget and a guarded square.
The unweighted factor/tree RMS excludes trigonometric coefficient
amplification and FFT error. Encrypted validation is tracked separately;
the full-ring GeLU baseline's 22.63-bit result remains a failed 23-bit control.

The plain37 script accepts repeated `--validation-report REPORT` arguments
and `--output PATH`. It independently checks the full N=16384 schedule,
fixed 23-bit target/evaluation gates, complex uniform approximation bound,
and propagated square gates. Missing functions keep aggregate encrypted
validation false; a failed report also returns exit status 1. Use a separate
output path when checking a repeat so the original failure evidence remains
available. Full GeLU and the untraced sigmoid repeat pass these checks; the
original plain37 sigmoid report fails and its cause remains unresolved.
Full tanh now passes the fixed 23-bit refresh/evaluation, complex uniform-bound,
and propagated-square checks. The complete repeat aggregate is recorded in
`python/estimates/narrow_ckks_ll14_plain37_repeat_validation.json`; the
original-report aggregate in `narrow_ckks_ll14_plain37_original_validation.json`
retains the sigmoid failure. Both contain all three functions with none
missing. The repeat aggregate is an accuracy result and does not establish
the original failure's cause. These checks do not qualify security.

`python/estimates/narrow_ckks_ll13_fbs_candidate.py` screens the low precision
FBS schedule selector217/rootDelta27/plain24/outputQ58 on [-4,4]. It uses
expanded selectors: optional packedQ254 exceeds the 218-bit LL13 budget.
It normalizes three bits before sigmoid/tanh squares and six before GeLU,
leaving productQ31 with scales24/21 and three guard bits. Fixed paper
precision gates are9.04/7.89/7.17 bits, respectively. The earlier key218
candidate passed small accuracy tests but its generic dense screen fell
below128 bits; those controls are retained. Dense217 passes the generic
screen at128.30 bits. Sparse-switch49 has an incomplete uniform-sparse
proxy result and does not qualify the public block constraint. Full encrypted
sigmoid validation passes at N=8192 with9.41 bits versus9.04 required,
including its retained square. Full GeLU also passes at8.18 bits versus7.17
required. Full tanh passes at 8.45 bits versus 7.89 required, including its
retained square. All three full-ring accuracy checks pass; structured-secret
security remains incomplete.

The candidate script also accepts repeated `--validation-report REPORT`
arguments and an optional `--output PATH`. It checks full N=8192 profile
metadata and the fixed target/evaluation and propagated square gates.
Partial results list missing functions; `encrypted_validation_passed` becomes
true only when sigmoid, GeLU, and tanh all pass. This flag covers accuracy;
`security_validated` remains false. It rejects small-ring or altered-gate
reports instead of promoting them to full-profile evidence.

To reproduce the LL13 process envelope, generate TFHEpp's `--storage REPORT`
and pass it to the candidate script with `--storage REPORT --memory-report
OUTPUT`. The script rejects a different schedule or a mismatch between the
compiled factor/DD/group payloads and the independent model. The current
estimate is12.91 GiB including10 GiB reserve, with a proposed16 GiB limit;
it is not measured full-ring RSS.

The security script defaults to
this repository's pinned lattice-estimator and keeps incomplete sparse-secret
proxy results separate from the dense-key screens. Full encrypted measurements
remain in TFHEpp's opt-in `ckks_narrow_benchmark` executable.

The streamed LL14 candidate search is reproducible with:

```sh
python3 python/narrowCKKSnoise.py --n 16384 --source-bits 48 --input-scale-bits 41 \
  --s2c-bits 37 --search --target-precision 16 --max-key-modulus 437 --streamed
```

The first candidate has selector modulus 379 bits, tree scale 49 bits,
plaintext scale 34 bits, and a 427-bit packed-key modulus. Its full NTT
cache would occupy about 223 GiB; preparing one public block at a time
needs about 6.2 GiB of cache. This estimate excludes ciphertext/key storage
and temporary arithmetic scratch. Smaller-ring Gaussian validation passed
in TFHEpp; security-sized encrypted validation remains required.

Functional outputs need an amplitude budget for the retained multiplication
level. A fixed-scale DD square leaves centered coefficient capacity
`2^(Qout - 2*scale_bits - 1)`. For real and imaginary slot components bounded
by `R`, a conservative square coefficient bound is `2*R^2`. This check is
separate from the standard sine refresh noise model:

```sh
python3 python/narrowCKKSnoise.py --n 16384 --source-bits 48 --input-scale-bits 44 \
  --s2c-bits 37 --selector-bits 379 --scale-bits 49 --plain-bits 34 \
  --message-bound 4 --range-only --retained-component-bound 4.01
```

The existing 100-bit output modulus fails this range check. Three guard bits
select output modulus 108, selector modulus 387, and packed-key modulus 435
at N=16384. These values fit the 437-bit modulus budget but require new
noise/security validation. `--retained-component-bound` also constrains the
ordinary parameter search and adds range evidence to single-profile reports.
Include approximation and encrypted evaluation error in the component bound.
The `dd_ll14_fbs_dense_selectors` and `dd_ll14_fbs_dense_packed_setup` security
cases screen the revised exposed key moduli; structured-secret security is
still a separate assessment.

### Prerequisites

- [Apptainer](https://apptainer.org/) (or Singularity) installed on your system
- Git submodules initialized:
  ```bash
  git submodule update --init --recursive
  ```

### Building the container

A pre-built `python/sagemath.sif` may already be present. To rebuild:

```bash
apptainer build python/sagemath.sif python/sagemath.def
```

### Running scripts

**Noise estimation scripts** (run from `python/`):

```bash
cd python
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/TFHEnoise.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/TFHEint.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/TFHElvl21.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/TFHElvl22.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/manyLUT.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/shortlwe.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/DirectPDF.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/CCbound.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/ConcreteCCbound.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/BFVnoise.py --preset tfhepp-lvl3simd-boot --B 15 --qbits-range 128:256:32
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/BFVvalidate.py
```

**Lattice security estimation scripts** (run from `python/`):

```bash
cd python
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/newTFHE.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/TFHE586.py
apptainer exec --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/verify128bit.py
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/TFHEprus_secure_128.py
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/shallowboot_structured_std128.py
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/shallowboot_lowdepth.py
python3 python/estimates/shallowboot_noise.py
```

The shallow-bootstrap screen covers TFHEpp's executable `n=1024`, `q=512`,
one-hot `h=64` source and its current `N=1024`, 32-bit-torus accumulator
proxy.  It reports the source's uniform-sparse-binary proxy separately from
the accumulator proxy: the one-hot structured-secret assumption still needs
the additional concrete analysis discussed in ePrint 2026/1730.

`shallowboot_lowdepth.py` records Algorithm 3's `n=1450`, `h=29`, `N=4096`,
`105 -> 50` bit schedule and screens its sparse-LWE source. Its Binary-NTT
RLWE security remains the paper's new assumption and is intentionally not
treated as a standard lattice-estimator result.
The checked local estimates and the source-security discrepancy are recorded
in [`python/estimates/shallowboot_lowdepth_results.md`](python/estimates/shallowboot_lowdepth_results.md).

`shallowboot_noise.py` follows the implemented Algorithm-3 PBC/QH-RLWE phase
variance, checks modulus wrap headroom, and applies every modulus switch. Use
`--lwe-h 29 --search-middle 13:49` to search the paper-sized chain's omitted
intermediate modulus. The recorded noise-feasible candidate uses
`--ring-n 8192 --modulus-chain 151 69 52 36 --switch-after 3 4 5`.
This estimator requires ordinary Python, not Sage.
The older boundary diagnostic printed by `shallowboot_lowdepth.py` excludes
ciphertext-product noise and must not be interpreted as a correctness margin.
Recorded output and the resulting diagnosis are in
[`python/estimates/shallowboot_noise_results.md`](python/estimates/shallowboot_noise_results.md).
The recorded `N=8192,Q=2^151,sigma'=0.75` ring proxy is 188.7 classical bits.
The general input `n=1450,h=37,q=512` proxy is 133.3 bits. The faster
structured input profile uses `n=1024,h=64` with 16-position one-hot blocks;
its uniform-sparse proxy is 170.3 bits and its actual distribution follows the
paper's structured-entropy assumption. The refreshed output key uses
`n=1450,h=60,Q'=2^15,sigma=3.2` (the smaller `n=1150` proxy is already 138.6
bits). The structured executable optionally stores every PBC `a` polynomial
as a 256-bit BLAKE3 seed, reducing its estimated PBC key from 0.797 to 0.398
GiB without increasing the measured online runtime.

**BatchBoot reassessment** (run from `python/`):

```bash
# Conservative functional-BatchBoot noise screen; no Sage dependency.
python3 BatchBoot.py --profile tfhepp-lvl1 --slots 1024 --hamming-weight 34

# Estimate both the sparse source and the accumulator target secrets.
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage \
  --bind "$(pwd):/work" sagemath.sif \
  sage -python /work/BatchBoot.py --profile tfhepp-lvl1 \
  --slots 1024 --hamming-weight 34 --security
```

`BatchBoot.py` follows the concrete radix-4 selector count in
`TFHEpp/include/tfhe/batchboot.hpp`: each EMP uses four external products per
stored radix-4 digit, including the final partially used digit when
`log2(slots)` is odd.  It treats the sparse source key and accumulator target
key as different LWE instances, since evaluation keys are encrypted under the
target key.  The reported failure value is a conservative Gaussian screening
bound; it does not cover FFT numerical error or serve as a correctness proof.
The built-in profiles are TFHEpp structs, not proposed production settings:
for a separate sparse input parameter, set `--source-alpha-bits` and rerun
`--security` for both source and target instances.
The latest local assessment and its exact estimator assumptions are recorded in
[`python/estimates/batchboot_results.md`](python/estimates/batchboot_results.md).
The same-checkout throughput comparison with TFHEpp's existing block-binary
implementation is recorded in
[`python/estimates/batchboot_vs_blockbinary.md`](python/estimates/batchboot_vs_blockbinary.md).

The `--no-home --env DOT_SAGE=/tmp/.sage` form avoids Sage trying to create
`~/.sage` on read-only container paths in rootless Apptainer environments.

**Block-binary key estimates** from ePrint 2023/958:

```bash
cd python
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/block_binary.py paper-table --quiet
apptainer exec --no-home --pwd /work --env DOT_SAGE=/tmp/.sage --bind "$(pwd):/work" sagemath.sif sage -python /work/estimates/block_binary.py search --profile tfhe636 --lwe-only --target 128
```

`paper-table` prints the paper's Table 1 values next to the locally computed
wrapper estimates.  `--lwe-only` skips the TRLWE-as-LWE side and is the mode to
use when searching for the TLWE dimension at a fixed TLWE noise size.

**Parameter search** (run from the repository root):

```bash
apptainer exec --bind "$(pwd):/work" python/sagemath.sif sage -python /work/python/noiseestimation/search_lvl03param.py
```

**BFV average-case noise estimation** can also run with normal Python when
SciPy is installed:

```bash
python3 python/BFVnoise.py --preset tfhepp-lvl3simd-boot --B 15 --qbits-range 128:512:64 --error-std 3.19
python3 python/BFVnoise.py --preset tfhepp-lvl3simd-boot --B-range 1:15
python3 python/BFVnoise.py --preset tfhepp-lvl5-boot --B 15
python3 python/BFVvalidate.py
```

**TFHEpp fixed-weight quadratic-KDM proof screen** uses exact rational
arithmetic and ordinary Python:

```bash
python3 python/proof/lvl5boot_renyi.py --self-test
python3 python/proof/lvl5boot_renyi.py --json
python3 python/proof/lvl5boot_gaussian_cluster.py --self-test
python3 python/proof/lvl5boot_gaussian_cluster.py --json
```

This checks the first necessary mean-energy margin of the equal-covariance
Rényi certificate against the actual `lvl5bootparam` secret, noise, and 35
pre-Double-Decomposition gadget rows. The current parameter fails that
specific sufficient condition already at its top gadget row. The matching
Lean module checks the exact obstruction arithmetic; see
`python/proof/README.md` for the result and its encoding/posterior scope.

**TFHEpp subset-key delayed-projection screen** source-binds the current word
sizes, dimensions, and error widths, rejects the lifted invertible-minor solver
by its exact noise budget, and evaluates the canonical-ternary second-moment
failure bound for genuinely short high-modulus preimages:

```bash
python3 python/proof/tfhe_subset_joint_screen.py --self-test
python3 python/proof/tfhe_short_preimage_screen.py --self-test
python3 python/proof/tfhe_short_preimage_screen.py --json
```

The screen now proves information-theoretic random-matrix existence for the
complete target family and checks the disjoint-block Gram/noise budget. It is
not a complete security certificate: efficient public recovery has an SIS
barrier, and the exact finite C++ error-law comparison remains open.

The Gaussian-cluster follow-up source-binds the actual 640-bit TFHEpp
parameters and evaluates a radius-two fixed-weight orbit cloud without
enumeration. That cloud has `137.1463` bits of perfect-overlap capacity, but
the uniform mask makes its expected nonidentity overlap smaller than
`2^-466.85` in total. Markov gives `K <= 1+2^-128` except with probability
below `2^-338`, so optimizing the Rényi order cannot produce a meaningful
lossiness bound. For the implemented signed-`int64` noise channel, the same
neighbors are support-disjoint except with probability below `2^-436`. The
matching Lean module checks the finite arithmetic and support-separation
theorem; details and precise scope are in `python/proof/README.md`.

**GL-SHIP Double-Decomposition noise estimation** uses only the Python
standard library:

```bash
python3 python/GLnoise.py
python3 python/GLnoise.py --preset n512p17 --stages
python3 python/GLnoise.py --preset n1024p17 --model correlated
python3 python/GLnoise.py --optimize-tree-scale
python3 python/GLnoise.py --preset n512p17 --arithmetic legacy --json
python3 python/GLnoise.py --preset n512p17 --target-precision 12 --strict
python3 python/GLvalidate.py
```

`GLnoise.py` expands the GL paper's abstract `epsilon_HE` term for TFHEpp's
coefficient-domain implementation. It tracks fresh and grouped-StC phase
noise, dense-to-sparse switching, encrypted masked columns, X-only HMux,
the five-level balanced product tree, output conjugation, two Gaussian
channels, and the final Y reconstruction. Double Decomposition is modeled
with active primary digits, exact Bbar limbs, evaluation-key error, and
modulus-down rounding. The default fused-DD mode follows the same operation
boundaries as hybrid RNS: masked candidates remain under `P*Q` until the one
ModDown in Equation (15), each HMux stage accumulates its body/mask and radix
branches before one ModDown, and product-tree nodes relinearize at their input
modulus before rescaling the resulting two-component ciphertext. DD replaces
the decomposition and recomposition representation, not this algorithm.

`--arithmetic legacy` reproduces the former TFHEpp path, which performed a
ModDown for every candidate and HMux switch and rescaled all four product
tensor components before relinearization. Its rescale floor is
`r00 + (r01+r10)s + r11*s^2`; the fused path has the ordinary `r0+r1*s`
floor. `--masked-moddown` remains available as a single-boundary diagnostic.
The `independent` model is an average-case variance sum; `correlated` is a
worst-aligned sensitivity screen.

The paper's precision experiment samples each real and imaginary input slot
uniformly from `[-1,1]`. The estimator propagates the corresponding GL
coefficient variance through grouped StC instead of assigning magnitude one
independently to every polynomial coefficient. Full-bootstrap sine and
initial-encoding errors use the same distribution; the direct half-bootstrap
continues to report a deterministic bounded-message sine error.

The three presets copy `Q`, `P`, StC size, gap, sparse-secret, and window data
from ePrint 2026/811 and copy TFHEpp's DD base/storage widths. The paper does
not publish the complete per-prime schedule, so q0 and product-tree scales are
reconstructed from the matched ePrint 2025/784 SHIP profiles and remain CLI
overrides. The output includes torus-storage, 128-bit security-ceiling,
phase-wrap, outside-depth, and precision margins. `--optimize-tree-scale`
spends only the already available output-depth headroom and selects the first
uniform tree scale that reaches the requested precision. With fused DD, the
reconstructed `n512p17` and `n1024p17` profiles reach the paper's 14.94- and
15.88-bit measurements at 47- and 50-bit tree scales, respectively, without
increasing `Q` or `P`. The reconstructed `n256p17` schedule remains below
target even at its maximum feasible 26-bit tree scale and is deliberately
reported as unresolved rather than production-ready.

This is a conservative parameter screen, not an RLWE security estimate or a
correctness proof. The default precision target is the paper's measured
hybrid-RNS result; a `BELOW TARGET` result means that the selected DD schedule
does not reproduce that precision, not that DD intrinsically needs a larger
ring or that the paper's RNS measurement is wrong.

**CLPX scheme-switch noise estimation** runs with Python, NumPy and SciPy.
Use the following commands from the repository root.

```bash
python3 -m unittest python.test_clpx_noise
python3 python/CLPXnoise.py --direction pipeline --validbit 64 --w 24
python3 python/CLPXnoise.py --direction pipeline --validbit 64 --w 20 --numdigit 5 --basebit 4 --carry-mode single
python3 python/CLPXnoise.py --compare-reverse-options --validbit 128 --input-log2-var 112.26
python3 python/CLPXnoise.py --direction switched-multiplication --paper-ss2clpx --validbit 64 --w 24 --shiftnum 6 --max-mults 1
```

The pipeline mode models both operands, one multiplication and the full
double-width reverse switch. It uses four ManyLUT outputs, `shiftnum=w/4`,
the three-row forward and four-row reverse gadgets, and three five-bit
lvl2-to-half key-switch levels. The default two-bit reverse digit layout
uses 613 PBS calls for 128 bits. The four-bit alternative uses 559.

The binary encoder uses Q=q/2 in raw torus units. The truncation proxy is
(Q/2^w)^2, and the signed decoder half-step is Q/2 before fixed allowances.
The Gaussian screen propagates input, key-switch, address and PBS errors
through both ramps. It checks the biased HomDecomp, extraction and carry
intervals and finally the signed Boolean outputs. Its variance additions
assume uncorrelated errors. The multiplication-only command reports both
the single-position tail and the union over positions. Its status uses
the latter and excludes switching failures.

The separate reverse envelope adds absolute errors and counts all executed
primitives including inter-block carry. It assumes each error exceeds
t times its RMS plus one rounding unit with probability at most
2 exp(-t^2/2). The input scale must cover the total error about valid CLPX
residues. The FFT and adaptive error tails remain assumptions. Neither
calculation certifies a failure rate for the C++ implementation.

`BFVnoise.py` implements the invariant-noise variance formulas from `600.pdf`
("Improving and Automating BFV Parameters Selection: An Average-Case Approach").
The default TFHEpp bootstrap preset estimates the final digit-removal
`PolyEval` over `PrimePower2Param`, so its plaintext modulus is
`114689^2`.  By default, `BFVnoise.py` builds the same bounded
digit-removal polynomial as `GetLowestDigitRemovalPolynomialOverRange(p, B)`
and evaluates its actual degree and scalar coefficients.  Use
`--poly-source degree` to run a degree-only sweep.

For `PolyEval`, the default `--circuit-model dependent` applies the Section 7
dependent-ciphertext bounds from `600.pdf`.  As in the paper's identical-input
examples, this omits the unknown `Var((nu*nu')|i)` term.  TFHEpp's
double-decomposition relinearization is still approximated by the paper's
key-switching variants, so treat the output as screening data.

The TFHEpp presets use TFHE-style normalized fresh noise by default, so changing
`--qbits` alone keeps the normalized error fixed.  Use `--error-std` when you
want the BFV paper's fixed absolute error model for ciphertext-modulus sweeps.

`BFVvalidate.py` reproduces the OpenFHE-based validation parameters from
`600.pdf` Tables 7 and 10: `t=65537`, `sigma=3.19`, `chi_s=chi_u=U3`, Hybrid
key switching, HPSPOVERQ multiplication, and `log2(q) ~= 60` for
encryption/addition or `log2(q) ~= 120` for one multiplication.  It checks the
paper's average-case "our" column, not the experimental OpenFHE samples.

**Geometric-LWE-Estimator scripts** (run from `python/`; note the `cwd` must be set inside the submodule for sage's relative `load()` paths to resolve):

```bash
cd python
apptainer exec --bind "$(pwd):/work" sagemath.sif bash -c "cd /work/Geometric-LWE-Estimator/section_5_1 && sage /work/leakylwr.sage.py"
```

## Notation correspondence (TFHEpp ↔ Python ↔ papers)

This repo keeps two “views” of parameters:

- **TFHEpp**: `../TFHEpp/include/params/*.hpp` (preferred names)
- **Python noise estimator**: `python/noiseestimation/params/*.py` and `python/noiseestimation/keyvariation.py`

The table below summarizes the intended correspondence and meaning.

| Concept | TFHEpp name (C++) | Python name | Typical paper notation | Meaning / notes |
|---|---|---|---|---|
| TLWE/TRLWE polynomial degree | `n`, `nbit` | `n`, `nbit` | `N` | `n = 2^nbit` for ring variants |
| GLWE dimension | `k` | `k` | `k` | Number of polynomials in secret key (TRLWE has `k+1` components) |
| Torus modulus | implicit via `using T = ...` | `q` | `q` or `2^w` | Python explicitly sets `q = 2^w`; TFHEpp’s `q` is `2^{digits(T)}` |
| Fresh noise (stdev) | `α` | `α` | `α` or `σ` | TFHEpp `α` is normalized (torus); Python stores `α` in integer-torus units (`α = α_norm * q`) and often uses `σ = α^2` |
| Fresh noise (variance) | (derived) | `σ` | `σ^2` | Python convention: `σ = α^2` (variance in integer-torus units) |
| TRGSW main decomposition levels | `l` | `l` | `ℓ` | Number of gadget digits for the “body” part |
| TRGSW nonce decomposition levels | `lₐ` | `lₐ` | `ℓ` | Levels for the “mask/nonce” part (TFHEpp can use distinct params for each half) |
| TRGSW main base (bits) | `Bgbit` | `ℬbit` | `log2(B)` | `Bg = 2^{Bgbit}`; Python uses `ℬ = 2^{ℬbit}` |
| TRGSW nonce base (bits) | `Bgₐbit` | `ℬₐbit` | `log2(B)` | `Bgₐ = 2^{Bgₐbit}`; Python uses `ℬₐ = 2^{ℬₐbit}` |
| TRGSW main base value | `Bg` | `ℬ` | `B` | Power-of-two base |
| TRGSW nonce base value | `Bgₐ` | `ℬₐ` | `B` | Power-of-two base |
| **Double Decomposition** auxiliary levels | `l̅`, `l̅ₐ` | `l̅`, `l̅ₐ` | `ℓ̅` / “#limbs” | Enables DD external product / blind rotation in TFHEpp (e.g. `lvl3param` in `128bit.hpp`) |
| **Double Decomposition** auxiliary base (bits) | `B̅gbit`, `B̅gₐbit` | `B̅gbit`, `B̅gₐbit` | `K` (limb size) | Auxiliary base is `2^{B̅gbit}` (paper `K` bits) |
| Key switching digits | `t` | `t` | `t` or `ℓ_ks` | Number of decomposition digits in KS key |
| Key switching base (bits) | `basebit` | `basebit` | `log2(β_ks)` | KS base is `2^{basebit}` |
| Secret key distribution range | `key_value_min/max` | (via coefficients below) | (depends) | TFHEpp samples secrets uniformly in `[min,max]` |
| Secret key mean/variance | (derived) | `expectation_key_coefficient`, `variance_key_coefficient` | `μ_s`, `σ_s^2` | Used by the estimator when modeling key-dependent noise terms |
| BFV plaintext modulus | `plain_modulus` | `t` | `t` | For BFV bootstrap finalization, `PrimePower2Param` uses `t = p^2 = 114689^2` |
| BFV ciphertext modulus bits | `std::numeric_limits<T>::digits` | `q_bits` | `log2(q)` | TFHEpp `lvl3simdparam` uses 128-bit torus coefficients |
| BFV digit-error bound | `bfv_bootstrap_digit_error_bound` | `B` | `B` | Defines the bounded low digit removed by the final BFV bootstrap polynomial |

## References

The noise estimator (`python/noiseestimation/keyvariation.py`) is based on the following papers. PDFs are stored in the `references/` directory.

- Ilaria Chillotti, Damien Ligier, Jean-Baptiste Orfila, and Samuel Tap, "Improved Programmable Bootstrapping with Larger Precision and Efficient Arithmetic Circuits for TFHE," IACR ePrint 2021/729. https://eprint.iacr.org/2021/729
- Thomas de Ruijter, Jan-Pieter D'Anvers, and Ingrid Verbauwhede, "Don't be mean: Reducing Approximation Noise in TFHE through Mean Compensation," IACR ePrint 2025/809. https://eprint.iacr.org/2025/809
- Ruida Wang, Jincheol Ha, Xuan Shen, Xianhui Lu, Chunling Chen, Kunpeng Wang, and Jooyoung Lee, "Refined TFHE Leveled Homomorphic Evaluation and Its Application," IACR ePrint 2024/1318. https://eprint.iacr.org/2024/1318
- Mariya Georgieva Belorgey, Sergiu Carpov, Nicolas Gama, Sandra Guasch, and Dimitar Jetchev, "Revisiting Key Decomposition Techniques for FHE: Simpler, Faster and More Generic," IACR ePrint 2023/771. https://eprint.iacr.org/2023/771
- Craig Gentry and Yongwoo Lee, "Fully Homomorphic Encryption for Matrix Arithmetic," IACR ePrint 2025/1935. https://eprint.iacr.org/2025/1935
- Jung Hee Cheon, Guillaume Hanrot, Jongmin Kim, and Damien Stehlé, "SHIP: A Shallow and Highly Parallelizable CKKS Bootstrapping Algorithm," IACR ePrint 2025/784. https://eprint.iacr.org/2025/784
- Rostin Shokri and Nektarios Georgios Tsoutsos, "Low-Depth Bootstrapping for Matrix-Native FHE," IACR ePrint 2026/811. https://eprint.iacr.org/2026/811
