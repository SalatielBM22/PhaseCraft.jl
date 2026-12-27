-- SPDX-FileCopyrightText: Copyright © 2026 SalatielBM22
-- SPDX-License-Identifier: MPL-2.0
import Mathlib

/-!
A PhaseCraft Q1.23 lowpass with 63 taps meets its limits at every real frequency.
The kernel of Lean checks everything below, down to the axioms of Mathlib; `native_decide` is not used.
The integers are those of `../certificate.json`; `verify_certificate.py` checks that the two files agree.
-/

namespace PhaseCraft

/-- `h[n] * 2^23` -/
def taps : List ℤ :=
  [-452, -1054, -1048, 105, 2693, 5094, 4818, -312, -9118, -16341, -14461, 556, 23949, 41186, 35221, -909,
   -53583, -90079, -75534, 1290, 109881, 183657, 154022, -1649, -226218, -389672, -343109, 1902, 610299, 1315660,
   1879792, 2095158, 1879792, 1315660, 610299, 1902, -343109, -389672, -226218, -1649, 154022, 183657, 109881,
   1290, -75534, -90079, -53583, -909, 35221, 41186, 23949, 556, -14461, -16341, -9118, -312, 4818, 5094, 2693,
   105, -1048, -1054, -452]

/-- Breakpoints of `x = cos ω`, times 65536. The last one lies past the end of the band. -/
def stopBreaks : List ℤ :=
  [-65536, -63999, -62463, -59391, -53247, -47103, -40959, -28671, -16383, -4095, 8193, 14337, 20481, 26625,
   29697, 32769]

def passBreaks : List ℤ :=
  [56755, 58950, 61146, 63341, 64439, 65537]

/-- The frequency response `H(e^{jω}) = ∑ h[n] e^{-jωn}`. -/
noncomputable def H (ω : ℝ) : ℂ :=
  ∑ n ∈ Finset.range 63, ((taps.getD n 0 : ℤ) : ℂ) / 2 ^ 23 * Complex.exp (-(ω * n * Complex.I))

/-! ### Integer polynomials as lists, low degree first -/

def ev (p : List ℤ) (x : ℝ) : ℝ := p.foldr (fun c acc => c + x * acc) 0

@[simp] lemma ev_nil (x : ℝ) : ev [] x = 0 := rfl
@[simp] lemma ev_cons (c : ℤ) (p : List ℤ) (x : ℝ) : ev (c :: p) x = c + x * ev p x := rfl

def add : List ℤ → List ℤ → List ℤ
  | [], q => q
  | a :: p, [] => a :: p
  | a :: p, b :: q => (a + b) :: add p q

lemma ev_add : ∀ (p q : List ℤ) (x : ℝ), ev (add p q) x = ev p x + ev q x
  | [], q, x => by simp [add]
  | a :: p, [], x => by simp [add]
  | a :: p, b :: q, x => by simp [add, ev_add p q x]; ring

def smul (c : ℤ) (p : List ℤ) : List ℤ := p.map (c * ·)

lemma ev_smul (c : ℤ) (p : List ℤ) (x : ℝ) : ev (smul c p) x = c * ev p x := by
  induction p with
  | nil => simp [smul]
  | cons a p ih =>
    have : smul c (a :: p) = (c * a) :: smul c p := rfl
    rw [this, ev_cons, ev_cons, ih]; push_cast; ring

/-- `(a + b t) p(t)` -/
def mulLin (a b : ℤ) (p : List ℤ) : List ℤ := add (smul a p) (0 :: smul b p)

lemma ev_mulLin (a b : ℤ) (p : List ℤ) (t : ℝ) : ev (mulLin a b p) t = (a + b * t) * ev p t := by
  simp only [mulLin, ev_add, ev_smul, ev_cons]; push_cast; ring

/-! ### Positivity on an interval

With `x = (a + b t) / (d (1 + t))`, `t ≥ 0`, the product `(d (1 + t))^n F(x)` is a polynomial in `t` with integer
coefficients. If none is negative and the constant one is positive, `F(x) > 0`. -/

/-- `(q, u)` with `u = (d (1 + t))^n` and `q = u * F(x)`, `n = F.length`. -/
def hom (a b d : ℤ) : List ℤ → List ℤ × List ℤ
  | [] => ([], [1])
  | c :: cs =>
    let r := hom a b d cs
    let u := mulLin d d r.2
    (add (smul c u) (mulLin a b r.1), u)

lemma hom_spec (a b d : ℤ) (x t : ℝ) (hx : (d + d * t) * x = a + b * t) :
    ∀ F : List ℤ, ev (hom a b d F).2 t = (d + d * t) ^ F.length ∧
      ev (hom a b d F).1 t = (d + d * t) ^ F.length * ev F x
  | [] => by simp [hom]
  | c :: cs => by
    obtain ⟨h2, h1⟩ := hom_spec a b d x t hx cs
    constructor
    · simp only [hom, ev_mulLin, h2, List.length_cons]; ring
    · simp only [hom, ev_add, ev_smul, ev_mulLin, h1, h2, List.length_cons, ev_cons, ← hx]; ring

def posCoeffs : List ℤ → Bool
  | [] => false
  | c :: cs => decide (0 < c) && cs.all (fun k => decide (0 ≤ k))

lemma ev_nonneg (t : ℝ) (ht : 0 ≤ t) : ∀ p : List ℤ, p.all (fun k => decide (0 ≤ k)) = true → 0 ≤ ev p t
  | [], _ => by simp
  | c :: cs, h => by
    simp only [List.all_cons, Bool.and_eq_true, decide_eq_true_eq] at h
    have h1 : (0 : ℝ) ≤ c := by exact_mod_cast h.1
    have h2 := ev_nonneg t ht cs h.2
    rw [ev_cons]; positivity

lemma ev_pos (t : ℝ) (ht : 0 ≤ t) (p : List ℤ) (h : posCoeffs p = true) : 0 < ev p t := by
  cases p with
  | nil => simp [posCoeffs] at h
  | cons c cs =>
    simp only [posCoeffs, Bool.and_eq_true, decide_eq_true_eq] at h
    have h1 : (0 : ℝ) < c := by exact_mod_cast h.1
    have h2 := ev_nonneg t ht cs h.2
    rw [ev_cons]; positivity

lemma pos_piece (F : List ℤ) (a b d : ℤ) (hd : 0 < d) (h : posCoeffs (hom a b d F).1 = true)
    (x : ℝ) (h1 : (a : ℝ) ≤ d * x) (h2 : d * x < b) : 0 < ev F x := by
  have hb : 0 < (b : ℝ) - d * x := by linarith
  have hd' : (0 : ℝ) < d := by exact_mod_cast hd
  set t : ℝ := (d * x - a) / (b - d * x) with ht_def
  have ht : 0 ≤ t := div_nonneg (by linarith) hb.le
  have hx : (d + d * t) * x = a + b * t := by
    rw [ht_def]; field_simp; ring
  have hq := (hom_spec a b d x t hx F).2
  have hu : (0 : ℝ) < (d + d * t) ^ F.length := by positivity
  have := ev_pos t ht _ h
  rw [hq] at this
  exact (mul_pos_iff_of_pos_left hu).mp this

/-- `F > 0` on every piece between consecutive breakpoints. -/
def checkPieces (F : List ℤ) (d : ℤ) : List ℤ → Bool
  | a :: b :: rest => posCoeffs (hom a b d F).1 && checkPieces F d (b :: rest)
  | _ => true

lemma pos_pieces (F : List ℤ) (d : ℤ) (hd : 0 < d) (x : ℝ) : ∀ (bs : List ℤ) (a : ℤ),
    checkPieces F d (a :: bs) = true → (a : ℝ) ≤ d * x → d * x < ((a :: bs).getLast (by simp) : ℤ) → 0 < ev F x
  | [], a, _, h1, h2 => by simp at h2; linarith
  | b :: rest, a, h, h1, h2 => by
    simp only [checkPieces, Bool.and_eq_true] at h
    by_cases hx : d * x < (b : ℝ)
    · exact pos_piece F a b d hd h.1 x h1 hx
    · exact pos_pieces F d hd x rest b h.2 (not_lt.mp hx) (by simpa using h2)

/-! ### The zero-phase response as a polynomial in `cos ω` -/

noncomputable def cosSum (ω : ℝ) : List ℤ → ℕ → ℝ
  | [], _ => 0
  | c :: cs, k => c * Real.cos (k * ω) + cosSum ω cs (k + 1)

/-- `∑ cs[i] T_{k+i}`, given `p = T_k` and `q = T_{k+1}` -/
def chebSum : List ℤ → List ℤ → List ℤ → List ℤ
  | [], _, _ => []
  | c :: cs, p, q => add (smul c p) (chebSum cs q (add (0 :: smul 2 q) (smul (-1) p)))

lemma ev_chebSum (ω : ℝ) : ∀ (cs p q : List ℤ) (k : ℕ), ev p (Real.cos ω) = Real.cos (k * ω) →
    ev q (Real.cos ω) = Real.cos ((k + 1 : ℕ) * ω) → ev (chebSum cs p q) (Real.cos ω) = cosSum ω cs k
  | [], _, _, _, _, _ => by simp [chebSum, cosSum]
  | c :: cs, p, q, k, hp, hq => by
    have hnext : ev (add (0 :: smul 2 q) (smul (-1) p)) (Real.cos ω) = Real.cos ((k + 1 + 1 : ℕ) * ω) := by
      rw [ev_add, ev_cons, ev_smul, ev_smul, hp, hq]
      have e1 : ((k + 1 + 1 : ℕ) : ℝ) * ω = ((k + 1 : ℕ) : ℝ) * ω + ω := by push_cast; ring
      have e2 : (k : ℝ) * ω = ((k + 1 : ℕ) : ℝ) * ω - ω := by push_cast; ring
      rw [e1, e2, Real.cos_add, Real.cos_sub]; push_cast; ring
    rw [chebSum, ev_add, ev_smul, hp, ev_chebSum ω cs q _ (k + 1) hq hnext, cosSum]

/-- The centre tap and twice the right half: `2^23 A(ω) = h₃₁ + 2 ∑ h₃₁₊ₖ cos(kω)`. -/
def half : List ℤ := taps.getD 31 0 :: smul 2 (taps.drop 32)

/-- `2^23 A` as a polynomial in `x = cos ω`. -/
def P : List ℤ := chebSum half [1] [0, 1]

noncomputable def A (ω : ℝ) : ℝ := cosSum ω half 0 / 2 ^ 23

lemma A_eq (ω : ℝ) : A ω = ev P (Real.cos ω) / 2 ^ 23 := by
  rw [A, P, ev_chebSum ω half [1] [0, 1] 0 (by simp) (by simp)]

lemma cosSum_eq (ω : ℝ) : ∀ (cs : List ℤ) (k : ℕ),
    cosSum ω cs k = ∑ i ∈ Finset.range cs.length, (cs.getD i 0 : ℝ) * Real.cos ((k + i : ℕ) * ω)
  | [], k => by simp [cosSum]
  | c :: cs, k => by
    rw [cosSum, cosSum_eq ω cs (k + 1), List.length_cons, Finset.sum_range_succ', add_comm]
    simp only [List.getD_cons_succ, List.getD_cons_zero, Nat.add_zero, Nat.add_assoc, Nat.add_comm 1]

/-- Linear phase: the delay is exactly 31 samples and `A` is real. -/
theorem linear_phase (ω : ℝ) : H ω = Complex.exp (-(ω * 31 * Complex.I)) * (A ω : ℂ) := by
  have hhalf : ∀ k ∈ Finset.range 31, half.getD (k + 1) 0 = 2 * taps.getD (32 + k) 0 := by decide
  have h0 : half.getD 0 0 = taps.getD 31 0 := by decide
  have hlen : half.length = 32 := by decide
  have hA : (A ω : ℂ) = ((taps.getD 31 0 : ℤ) : ℂ) / 2 ^ 23 + ∑ k ∈ Finset.range 31,
      ((taps.getD (32 + k) 0 : ℤ) : ℂ) / 2 ^ 23 *
        (Complex.exp ((k + 1 : ℕ) * ω * Complex.I) + Complex.exp (-((k + 1 : ℕ) * ω * Complex.I))) := by
    rw [A, cosSum_eq, hlen, Finset.sum_range_succ', h0]
    push_cast
    rw [add_div, Finset.sum_div, add_comm]
    congr 1
    · simp
    · refine Finset.sum_congr rfl fun k hk => ?_
      have hc := Complex.two_cos (((k : ℂ) + 1) * ω)
      rw [hhalf k hk]
      push_cast
      rw [zero_add, ← neg_mul, ← hc]
      ring
  have hsplit : H ω = (∑ k ∈ Finset.range 31, ((taps.getD (32 + k) 0 : ℤ) : ℂ) / 2 ^ 23 *
        Complex.exp (-(ω * (31 - 1 - k : ℕ) * Complex.I))) +
      ((taps.getD 31 0 : ℤ) : ℂ) / 2 ^ 23 * Complex.exp (-(ω * (31 : ℕ) * Complex.I)) +
      ∑ k ∈ Finset.range 31, ((taps.getD (32 + k) 0 : ℤ) : ℂ) / 2 ^ 23 *
        Complex.exp (-(ω * (32 + k : ℕ) * Complex.I)) := by
    rw [H, show (63 : ℕ) = 32 + 31 from rfl, Finset.sum_range_add, Finset.sum_range_succ,
      ← Finset.sum_range_reflect _ 31]
    congr 2
  rw [hsplit, hA, mul_add, Finset.mul_sum, add_right_comm, ← Finset.sum_add_distrib, add_comm]
  congr 1
  · push_cast; ring
  · refine Finset.sum_congr rfl fun k hk => ?_
    have hk' : k ≤ 30 := by have := Finset.mem_range.mp hk; omega
    have e1 : Complex.exp (-(ω * (31 - 1 - k : ℕ) * Complex.I)) =
        Complex.exp (-(ω * 31 * Complex.I)) * Complex.exp ((k + 1 : ℕ) * ω * Complex.I) := by
      rw [← Complex.exp_add]; congr 1
      rw [show 31 - 1 - k = 30 - k from rfl, Nat.cast_sub hk']; push_cast; ring
    have e2 : Complex.exp (-(ω * (32 + k : ℕ) * Complex.I)) =
        Complex.exp (-(ω * 31 * Complex.I)) * Complex.exp (-((k + 1 : ℕ) * ω * Complex.I)) := by
      rw [← Complex.exp_add]; congr 1; push_cast; ring
    rw [e1, e2]; ring

theorem norm_H (ω : ℝ) : ‖H ω‖ = |A ω| := by
  rw [linear_phase, norm_mul, Complex.norm_real, Real.norm_eq_abs]
  have : Complex.exp (-(ω * 31 * Complex.I)) = Complex.exp ((-(ω * 31) : ℝ) * Complex.I) := by
    congr 1; push_cast; ring
  rw [this, Complex.norm_exp_ofReal_mul_I, one_mul]

/-! ### The limits. `F = 25000 (δ ± (A - target)) 2^23` with `δ = 1/25000` -/

def upper (target : ℤ) : List ℤ := add [2 ^ 23 * (1 + 25000 * target)] (smul (-25000) P)
def lower (target : ℤ) : List ℤ := add [2 ^ 23 * (1 - 25000 * target)] (smul 25000 P)

lemma stop_upper : checkPieces (upper 0) 65536 stopBreaks = true := by decide +kernel
lemma stop_lower : checkPieces (lower 0) 65536 stopBreaks = true := by decide +kernel
lemma pass_upper : checkPieces (upper 1) 65536 passBreaks = true := by decide +kernel
lemma pass_lower : checkPieces (lower 1) 65536 passBreaks = true := by decide +kernel

lemma limit_of_pos (target : ℤ) (ω : ℝ) (hu : 0 < ev (upper target) (Real.cos ω))
    (hl : 0 < ev (lower target) (Real.cos ω)) : |A ω - target| < 1 / 25000 := by
  rw [upper, ev_add, ev_smul] at hu
  rw [lower, ev_add, ev_smul] at hl
  simp only [ev_cons, ev_nil] at hu hl
  push_cast at hu hl
  rw [A_eq, abs_lt]
  constructor <;> [skip; skip] <;> (field_simp; nlinarith)

/-- **Stopband.** `|H(e^{jω})| < 1/25000` (-87.96 dB) for every real `ω` in `[π/3, π]`. -/
theorem stopband (ω : ℝ) (h1 : Real.pi / 3 ≤ ω) (h2 : ω ≤ Real.pi) : ‖H ω‖ < 1 / 25000 := by
  have hc : Real.cos ω ≤ 1 / 2 := by
    rw [← Real.cos_pi_div_three]
    exact Real.cos_le_cos_of_nonneg_of_le_pi (by positivity) h2 h1
  have hm := Real.neg_one_le_cos ω
  have key : ∀ F, checkPieces F 65536 stopBreaks = true → 0 < ev F (Real.cos ω) := fun F hF =>
    pos_pieces F 65536 (by norm_num) _ _ _ hF (by push_cast; linarith) (by simp; linarith)
  have := limit_of_pos 0 ω (key _ stop_upper) (key _ stop_lower)
  rw [norm_H]; simpa using this

/-- **Passband.** The gain deviates from 1 by less than 1/25000 for every real `ω` in `[0, π/6]`. -/
theorem passband (ω : ℝ) (h1 : 0 ≤ ω) (h2 : ω ≤ Real.pi / 6) : |‖H ω‖ - 1| < 1 / 25000 := by
  have hc : Real.sqrt 3 / 2 ≤ Real.cos ω := by
    rw [← Real.cos_pi_div_six]
    exact Real.cos_le_cos_of_nonneg_of_le_pi h1 (by linarith [Real.pi_pos]) h2
  have hs : (56755 / 32768 : ℝ) ≤ Real.sqrt 3 := Real.le_sqrt_of_sq_le (by norm_num)
  have hm := Real.cos_le_one ω
  have key : ∀ F, checkPieces F 65536 passBreaks = true → 0 < ev F (Real.cos ω) := fun F hF =>
    pos_pieces F 65536 (by norm_num) _ _ _ hF (by push_cast; linarith) (by simp; linarith)
  have h := limit_of_pos 1 ω (key _ pass_upper) (key _ pass_lower)
  have hpos : 0 < A ω := by
    have := (abs_lt.mp h).1; push_cast at this; linarith
  rw [norm_H, abs_of_pos hpos]; simpa using h

end PhaseCraft

#print axioms PhaseCraft.stopband
#print axioms PhaseCraft.passband
#print axioms PhaseCraft.linear_phase
