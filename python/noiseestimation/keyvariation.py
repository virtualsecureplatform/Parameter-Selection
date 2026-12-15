import  numpy as np

# Helpers for Double Decomposition (TFHEpp "DD"/bivariate) parameters.
# If a parameter set does not define DD fields, we treat it as "no DD".
def _get_first_attr(obj, names, default):
    for name in names:
        if hasattr(obj, name):
            return getattr(obj, name)
    return default

def _dd_levels(P, nonce: bool) -> int:
    if nonce:
        # Identifier normalization (PEP 3131 / NFKC) can turn `l̅ₐ` into `l̅a`.
        return int(_get_first_attr(P, ["l̅ₐ", "l̅a"], 1))
    return int(_get_first_attr(P, ["l̅"], 1))

def _dd_basebit(P, nonce: bool) -> int:
    if nonce:
        # Identifier normalization can turn `B̅gₐbit` into `B̅gabit`.
        return int(_get_first_attr(P, ["B̅gₐbit", "B̅gabit"], 0))
    return int(_get_first_attr(P, ["B̅gbit"], 0))

def _qbit_from_q(q: int) -> int:
    # q is expected to be a power of two in all parameter sets used here.
    return int(q).bit_length() - 1

def _decomp_round_variance_pow2(q: int, basebit: int, levels: int, lbar: int = 1, bbarbit: int = 0) -> float:
    """
    Rounding variance for approximate gadget decomposition of a torus integer of width log2(q),
    when keeping the most significant `levels*basebit` bits.

    Notes on TFHEpp Double Decomposition (DD):
    - In TFHEpp's current DD ExternalProduct (see `../TFHEpp/include/trgsw.hpp`), the *input*
      polynomial is decomposed using the primary `(l, Bgbit)` only; auxiliary `(l̅, B̅gbit)` is
      used to store TRGSW rows in "limbs" and then recombined.
    - Therefore, DD does not increase the number of kept bits in the *input* decomposition, and
      the rounding variance here depends only on `(levels, basebit)`.

    The parameters `lbar`/`bbarbit` are accepted for backward compatibility but ignored.
    """
    qbit = _qbit_from_q(q)
    levels = int(levels)
    basebit = int(basebit)
    kept_bits = levels * basebit
    remaining_bits = qbit - kept_bits
    if remaining_bits <= 0:
        return 0.0
    roundwidth = float(2 ** remaining_bits)
    return roundwidth * roundwidth / 12.0 - 1.0 / 12.0

def _trlwe_base_round_variance_pow2(q: int, basebit: int, levels: int) -> float:
    """
    Rounding variance for representing a torus integer (width log2(q)) using `levels` digits in
    base `2^basebit` (i.e., keeping `levels*basebit` most significant bits).

    This is used to model truncation when TFHEpp stores TRGSW rows using auxiliary DD limbs
    (`TRLWEBaseBbarDecompose*` in `../TFHEpp/include/trgsw.hpp`).
    """
    qbit = _qbit_from_q(q)
    basebit = int(basebit)
    levels = int(levels)
    kept_bits = levels * basebit
    if kept_bits > qbit:
        raise ValueError(f"invalid limb cover: levels*basebit={kept_bits} exceeds qbit={qbit}")
    remaining_bits = qbit - kept_bits
    if remaining_bits == 0:
        return 0.0
    roundwidth = float(2 ** remaining_bits)
    return roundwidth * roundwidth / 12.0 - 1.0 / 12.0

# https://eprint.iacr.org/2021/729
def extpnoisecalc(P,α,β,exp,var):
    # Step 1
    lbar = _dd_levels(P, nonce=False)
    lbara = _dd_levels(P, nonce=True)
    bbarbit = _dd_basebit(P, nonce=False)
    bbarabit = _dd_basebit(P, nonce=True)
    # DD stores TRGSW rows by decomposing TRLWE rows in base B̅g; this can introduce truncation
    # unless the limbs fully cover q's bit-width. Model it as additional TRGSW row noise.
    dd_rowvar_nonce = _trlwe_base_round_variance_pow2(P.q, bbarabit, lbara) if lbara > 1 else 0.0
    dd_rowvar_main = _trlwe_base_round_variance_pow2(P.q, bbarbit, lbar) if lbar > 1 else 0.0
    res1 = (P.lₐ * P.k * P.n * (P.ℬₐ**2 + 2.) / 12.) * (α + dd_rowvar_nonce) + (
        P.l * P.n * (P.ℬ**2 + 2.) / 12.
    ) * (α + dd_rowvar_main)
    # Step 2

    nonce_roundvar = _decomp_round_variance_pow2(P.q, int(P.ℬₐbit), int(P.lₐ))
    nonnonce_roundvar = _decomp_round_variance_pow2(P.q, int(P.ℬbit), int(P.l))
    noncevar = nonce_roundvar * (
        P.k * P.n * (P.variance_key_coefficient + P.expectation_key_coefficient**2)
    ) + P.k * P.n/4 * P.variance_key_coefficient
    nonnoncevar = nonnonce_roundvar
    trgswvar = β+noncevar+nonnoncevar
    squareexp = 1 / 4. * (1. - P.k * P.n * P.expectation_key_coefficient)**2
    # Last Part seems to be integer representation specific.
    return res1 + (var+exp**2)*trgswvar + var*squareexp

# https://eprint.iacr.org/2025/809
def brnoisecalc(lowP,highP = None, σ = 0):
    if highP is None:
        highP = lowP.targetP
        lowP = lowP.domainP
    acc = σ
    for i in range(lowP.k*lowP.n):
        acc = cmuxnoisecalc(highP,highP.σ,acc,acc,lowP.expectation_key_coefficient,lowP.variance_key_coefficient)
    return np.float64(acc)

def unrollbrnoisecalc(lowP,highP,m):
    res1 = highP.l * (highP.k + 1.) * highP.n * (highP.ℬ**2 + 2.) / 12. * (2**m - 1)*(highP.α)**2
    res2 = (highP.q**2-highP.ℬ**(2*highP.l)) / (24 * highP.ℬ**(2*highP.l)) * (1. + highP.k * highP.n * (lowP.variance_key_coefficient + lowP.expectation_key_coefficient**2)) + highP.k * highP.n/8 * lowP.variance_key_coefficient  + 1 / 16. * (1. - highP.k * highP.n * lowP.expectation_key_coefficient)**2; # Last Part seems to be integer representation specific.
    return lowP.k * lowP.n/m * (res1+res2)

def iks_rounding_variance(highP, lowP, precision):
    """Mask and body rounding in target units for power-of-two moduli.

    Assume independent uniform discarded bits and independent secret
    coefficients. TFHEpp rounds ties up. The mask residual (input minus
    rounded) is uniform on [-M/2, M/2-1] in source units for M > 1.
    The body is rounded separately when narrowing the torus.
    """
    scale = lowP.q / highP.q
    step = max(1, highP.q // (1 << precision))
    variance = (step**2 - 1) / 12
    mean_square = 0.25 if step > 1 else 0.0
    second = highP.variance_key_coefficient + highP.expectation_key_coefficient**2
    mask = highP.k * highP.n * (
        variance * second + mean_square * highP.variance_key_coefficient
    )
    body_step = max(1, highP.q // lowP.q)
    body = (body_step**2 - 1) / 12
    return (mask + body) * scale**2


def iksnoisecalc(lowP, highP=None, funcP=None):
    """Identity switch variance with a conservative allowance for all rows."""
    if highP is None:
        funcP = lowP
        highP = funcP.domainP
        lowP = funcP.targetP
    rounding = iks_rounding_variance(highP, lowP, funcP.basebit * funcP.t)
    return rounding + highP.k * highP.n * funcP.t * lowP.α**2


def privksnoisecalc(lowP,highP=None,funcP=None):
    if highP is None:
        funcP = lowP
        highP = lowP.domainP
        lowP = lowP.targetP
    # return 1/12*highP.k*highP.n*(2**(-2*(funcP.basebit*funcP.t)))+funcP.t*highP.k*highP.n*(lowP.α**2)
    roundwidth = 2**(-funcP.basebit*funcP.t-1) * lowP.q
    round_variance = roundwidth**2/12 - 1/12
    round_expectation = -1./2
    return (highP.k*highP.n+1)*((round_variance*highP.variance_key_coefficient+round_variance*highP.expectation_key_coefficient**2+round_expectation**2 * highP.variance_key_coefficient)+funcP.t*(lowP.α**2))

def mrlweikscalc(lowP,highP):
    res1 = lowP.l * (lowP.k + 1.) * lowP.n * (lowP.ℬ**2 + 2.) / 12. * lowP.α**2
    roundwidth = 2**(-lowP.ℬbit*lowP.l) * lowP.q
    round_variance = roundwidth**2/12 - 1/12
    round_expectation = -1./2
    res2 = (lowP.q**2-lowP.ℬ**(2*lowP.l)) / (24 * lowP.ℬ**(2*lowP.l)) * (1. + lowP.k * lowP.n * (highP.variance_key_coefficient + highP.expectation_key_coefficient**2)) + lowP.k * lowP.n/8 * highP.variance_key_coefficient  + 1 / 16. * (1. - lowP.k * lowP.n * highP.expectation_key_coefficient)**2; # Last Part seems to be integer representation specific.
    return res1+lowP.n*res2

# In CMUX, max(β,γ) must be retain since one of the input is selected.
def cmuxnoisecalc(P,α,β,γ,exp,var):
    # must be binominal distribution
    assert(abs(exp)<=1)
    assert(abs(var)<=1/2.)
    lbar = _dd_levels(P, nonce=False)
    lbara = _dd_levels(P, nonce=True)
    # Step 1
    bbarbit = _dd_basebit(P, nonce=False)
    bbarabit = _dd_basebit(P, nonce=True)
    dd_rowvar_nonce = _trlwe_base_round_variance_pow2(P.q, bbarabit, lbara) if lbara > 1 else 0.0
    dd_rowvar_main = _trlwe_base_round_variance_pow2(P.q, bbarbit, lbar) if lbar > 1 else 0.0
    res1 = (P.lₐ * P.k * P.n * (P.ℬₐ**2 + 2.) / 12.) * (α + dd_rowvar_nonce) + (
        P.l * P.n * (P.ℬ**2 + 2.) / 12.
    ) * (α + dd_rowvar_main)
    # Step 2

    nonce_roundvar = _decomp_round_variance_pow2(P.q, int(P.ℬₐbit), int(P.lₐ))
    nonnonce_roundvar = _decomp_round_variance_pow2(P.q, int(P.ℬbit), int(P.l))
    noncevar = nonce_roundvar * (P.k * P.n * (P.variance_key_coefficient + P.expectation_key_coefficient**2)) + P.k * P.n/4 * P.variance_key_coefficient
    nonnoncevar = nonnonce_roundvar
    trgswvar = noncevar+nonnoncevar
    squareexp = 1 / 4. * (1. - P.k * P.n * P.expectation_key_coefficient)**2
    # Last Part seems to be integer representation specific.
    return res1 + (var+exp**2)*trgswvar + var*squareexp + max(β,γ)

    

def brroundnoise(domainP,targetP=None,ϑ=0):
    if targetP == None:
        targetP = domainP.targetP
        domainP = domainP.domainP
    roundwidth = domainP.q/(4*(targetP.n/2**ϑ))
    round_variance = (2*roundwidth)**2/12 - 1/12
    round_expectation = -1./2
    # return domainP.k*domainP.n*(round_variance*domainP.variance_key_coefficient+round_variance*domainP.expectation_key_coefficient**2+round_expectation**2 * domainP.variance_key_coefficient)
    return round_variance*(domainP.k*domainP.n*domainP.variance_key_coefficient+1)

def cbnoisecalc(brP,privksP):
    assert(brP.targetP == privksP.domainP)
    return brnoisecalc(brP)*((privksP.targetP.q/brP.targetP.q)**2)+privksnoisecalc(privksP)

# https://eprint.iacr.org/2021/729
def autoextpnoiseccalc(P):
    # Step 1
    res1 = (P.lₐ * P.k * P.n * (P.ℬₐ**2 + 2.) / 12) * P.σ
    # Step 2

    noncevar = (P.q**2-P.ℬₐ**(2*P.lₐ)) / (12 * P.ℬₐ**(2*P.lₐ)) * (P.k * P.n * (P.variance_key_coefficient + P.expectation_key_coefficient**2)) + P.k * P.n/4 * P.variance_key_coefficient
    trgswvar = noncevar
    squareexp = 1 / 4. * (- P.k * P.n * P.expectation_key_coefficient)**2
    # Last Part seems to be integer representation specific.
    return res1 + P.n*(P.variance_key_coefficient+P.expectation_key_coefficient**2)*trgswvar + P.n*P.variance_key_coefficient*squareexp

def annihilaterecursive(P,nbit,α):
    if(nbit==0):
        return α
    else:
        # return extpnoisecalc(P,P.σ,annihilaterecursive(P,nbit-1,α),P.expectation_key_coefficient,P.variance_key_coefficient) # Our algorithm divides the ciphertext in each loop
        return annihilaterecursive(P,nbit-1,α) + autoextpnoiseccalc(P)# Our algorithm divides the ciphertext in each loop

def annihilatecalc(P,α):
    return annihilaterecursive(P,P.nbit,α)

# https://eprint.iacr.org/2024/1318
def annihilatecbnoisecalc(domainP,targetP,ahP=None):
    if ahP == None:
        ahP = targetP
        targetP = domainP.targetP
        domainP = domainP.domainP
    # return extpnoisecalc(ahP,targetP.σ,annihilatecalc(ahP,brnoisecalc(domainP,targetP)),targetP.n*targetP.expectation_key_coefficient,targetP.n*targetP.variance_key_coefficient)
    # the brnoise will be annihilated except for the constant term
    return (targetP.variance_key_coefficient+targetP.expectation_key_coefficient**2)*brnoisecalc(domainP,targetP)+extpnoisecalc(ahP,targetP.σ,annihilatecalc(ahP,0),np.sqrt(targetP.n)*targetP.expectation_key_coefficient,targetP.n*targetP.variance_key_coefficient)

def romnoisecalc(brP,privksP,ROMaddress):
    # return dataP.α**2+ROMaddress*cmuxnoisecalc(dataP,np.sqrt(cbnoisecalc(addressP,middleP,dataP,privksP)))+iksnoisecalc(addressP,dataP,ikP)
    σ = privksP.targetP.α**2
    for i in range(ROMaddress):
        σ = cmuxnoisecalc(privksP.targetP,cbnoisecalc(brP,privksP),σ,σ,1,0)
    return σ

def annihilateromnoisecalc(brP,ahP,ROMaddress):
    # return dataP.α**2+ROMaddress*cmuxnoisecalc(dataP,np.sqrt(cbnoisecalc(addressP,middleP,dataP,privksP)))+iksnoisecalc(addressP,dataP,ikP)
    σ = brP.targetP.α**2
    for i in range(ROMaddress):
        σ = cmuxnoisecalc(brP.targetP,annihilatecbnoisecalc(brP.domainP,brP.targetP,ahP),σ,σ,1,0)
    return σ

def ramnoisecalc(brP,iksP,cbbrP,privksP,RAMaddress,σ=None):
    assert(cbbrP.targetP == privksP.domainP)
    assert(brP.targetP == privksP.targetP)
    assert(iksP.targetP == brP.domainP)
    if σ == None:
        σ  = brnoisecalc(brP)
    for i in range(RAMaddress):
        σ = cmuxnoisecalc(privksP.targetP,cbnoisecalc(cbbrP,privksP),σ,σ,1,0)
    return σ+iksnoisecalc(iksP)

def annihilateramnoisecalc(brP,iksP,ahP,RAMaddress,σ=None):
    assert(iksP.targetP == brP.domainP)
    if σ == None:
        σ  = brnoisecalc(brP)
    for i in range(RAMaddress):
        σ = cmuxnoisecalc(brP.targetP,annihilatecbnoisecalc(brP,ahP),σ,σ,1,0)
    return σ+iksnoisecalc(iksP)

from scipy.special import erfc
def erfccalc(P,intereval,σ):
    return erfc((P.q/intereval)/np.sqrt(2*σ))
