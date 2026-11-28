import Mathlib

/-!
# D5 random substitution: partial Lean 4 formalization

Companion to `d5_jamming.tex`. This file contains exact algebraic lemmas and
finite modular checks, plus definitions of the global geometric objects.
It is NOT a formal proof of the main manuscript theorem: the reduction from
the geometric statements to these lemmas is not formalized.

Checked with Lean 4.37.0-rc1 and mathlib v4.37.0-rc1 (revision 31ce06ea):
the file compiles without errors, contains no `sorry`, and `#print axioms`
reports only `propext`, `Classical.choice` and `Quot.sound` for every theorem.
The finite checks are proved by `decide`, i.e. by kernel reduction.
The modular certificates below are for the instance L = 8 of the manuscript.

Coordinates in the manuscript are indexed 1,...,5; here they are 0,...,4.
The squared exclusion distance is 2, so no square roots are required.
-/

open scoped BigOperators

namespace D5Jamming

abbrev ZVec := Fin 5 → ℤ
abbrev Vec := Fin 5 → ℝ

def D5 (x : ZVec) : Prop := (∑ i : Fin 5, x i) % 2 = 0

def hole (x : ZVec) : Prop :=
  D5 x ∧ x 4 = 0 ∧ ∀ i : Fin 4, x i.castSucc = 0 ∨ x i.castSucc = 1

def realVec (x : ZVec) : Vec := fun i => (x i : ℝ)

noncomputable def center : Vec := fun i => if i = 4 then 0 else 1 / 2

def sqDist (x y : Vec) : ℝ := ∑ i : Fin 5, (x i - y i)^2

def isPacking (X : Set Vec) : Prop :=
  ∀ x ∈ X, ∀ y ∈ X, x ≠ y → 2 ≤ sqDist x y

def isSaturated (X : Set Vec) : Prop :=
  ∀ y : Vec, ∃ x ∈ X, sqDist x y < 2

def safe (i : Fin 5) (r : ℤ) : Prop :=
  if i = 4 then r % 8 ≠ 0 else r % 8 ≠ 0 ∧ r % 8 ≠ 1

def backboneZ : Set ZVec :=
  {x | D5 x ∧ ∃ i : Fin 5, safe i (x i)}

def anchor (z : ZVec) : Vec := fun i => 8 * (z i : ℝ)

def restored (z : ZVec) (x : ZVec) : Vec := anchor z + realVec x

noncomputable def inserted (z : ZVec) : Vec := anchor z + center

def packingCenters (mark : ZVec → Bool) : Set Vec :=
  (realVec '' backboneZ) ∪
  {y | ∃ z : ZVec, mark z = false ∧ ∃ x : ZVec, hole x ∧ y = restored z x} ∪
  {y | ∃ z : ZVec, mark z = true ∧ y = inserted z}

/-! ## 1. Exact finite motif counts and contacts (Sections 2 and 5) -/

abbrev Bits := Fin 2 × Fin 2 × Fin 2 × Fin 2

abbrev evenBits (b : Bits) : Prop :=
  (b.1.val + b.2.1.val + b.2.2.1.val + b.2.2.2.val) % 2 = 0

abbrev oddBits (b : Bits) : Prop := ¬ evenBits b

theorem eight_even_bits :
    (Finset.univ.filter (fun b : Bits => evenBits b)).card = 8 := by
  decide

theorem eight_odd_bits :
    (Finset.univ.filter (fun b : Bits => oddBits b)).card = 8 := by
  decide

theorem sixteen_contact_choices :
    (Finset.univ.filter (fun b : Bits × Fin 2 => oddBits b.1)).card = 16 := by
  decide

-- Integer coordinates multiplied by 2: the new center is (1,1,1,1,0).
-- The exclusion squared distance in these doubled units is 8.
def doubledMotifDistance (b : Bits) (fifth : ℤ) : ℤ :=
    (2 * (b.1.val : ℤ) - 1)^2 +
    (2 * (b.2.1.val : ℤ) - 1)^2 +
    (2 * (b.2.2.1.val : ℤ) - 1)^2 +
    (2 * (b.2.2.2.val : ℤ) - 1)^2 + (2 * fifth)^2

theorem old_motif_distance : ∀ b : Bits, doubledMotifDistance b 0 = 4 := by
  decide

theorem upper_contact_distance : ∀ b : Bits, doubledMotifDistance b 1 = 8 := by
  decide

theorem lower_contact_distance : ∀ b : Bits, doubledMotifDistance b (-1) = 8 := by
  decide

/-! ## 2. Scalar saturation certificates (Section 3)
These are the actual real inequalities used in the nearest-point proof.
The reduction from the full lattice to these inequalities is not yet formalized.
-/

lemma square_mono_nonnegative {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) :
    a^2 ≤ b^2 := by
  have hb : 0 ≤ b := le_trans ha hab
  have hprod := mul_nonneg (sub_nonneg.mpr hab) (add_nonneg hb ha)
  nlinarith only [hprod]

lemma cover_small (s a b c d e : ℝ)
    (hs : 0 ≤ s) (hs' : s ≤ 1/2)
    (ha : 0 ≤ a) (ha' : a ≤ s) (hb : 0 ≤ b) (hb' : b ≤ s)
    (hc : 0 ≤ c) (hc' : c ≤ s) (hd : 0 ≤ d) (hd' : d ≤ s)
    (he : 0 ≤ e) (he' : e ≤ s) :
    a^2 + b^2 + c^2 + d^2 + e^2 ≤ 5/4 := by
  have h1 := square_mono_nonnegative ha ha'
  have h2 := square_mono_nonnegative hb hb'
  have h3 := square_mono_nonnegative hc hc'
  have h4 := square_mono_nonnegative hd hd'
  have h5 := square_mono_nonnegative he he'
  have h6 := square_mono_nonnegative hs hs'
  nlinarith only [h1,h2,h3,h4,h5,h6]

lemma cover_large (s a b c d : ℝ)
    (hs : 1/2 ≤ s) (hs' : s ≤ 1)
    (ha : 0 ≤ a) (ha' : a ≤ 1-s) (hb : 0 ≤ b) (hb' : b ≤ 1-s)
    (hc : 0 ≤ c) (hc' : c ≤ 1-s) (hd : 0 ≤ d) (hd' : d ≤ 1-s) :
    s^2 + a^2 + b^2 + c^2 + d^2 ≤ 5/4 := by
  have h1 := square_mono_nonnegative ha ha'
  have h2 := square_mono_nonnegative hb hb'
  have h3 := square_mono_nonnegative hc hc'
  have h4 := square_mono_nonnegative hd hd'
  have hp : 0 ≤ (s-1/2)*(1-s) := by
    apply mul_nonneg <;> linarith
  -- Convex quadratic: s^2+4(1-s)^2 <= 3/2-s/2 <= 5/4.
  nlinarith only [h1,h2,h3,h4,hp,hs]

lemma saturation_large_case (m a b c t : ℝ)
    (hm : 1/2 < m) (hm' : m ≤ 1)
    (ha : 0 ≤ a) (ha' : a ≤ 1-m) (hb : 0 ≤ b) (hb' : b ≤ 1-m)
    (hc : 0 ≤ c) (hc' : c ≤ 1-m) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    m^2 + a^2 + b^2 + c^2 + t^2 < 2*(m+t) := by
  have h1 := square_mono_nonnegative ha ha'
  have h2 := square_mono_nonnegative hb hb'
  have h3 := square_mono_nonnegative hc hc'
  have hp : 0 < (m-1/2)*(3/2-m) := by
    apply mul_pos <;> linarith
  have htprod : 0 ≤ t*(2-t) := by
    apply mul_nonneg <;> linarith
  nlinarith only [h1,h2,h3,hp,htprod]

lemma saturation_small_case (m a b c d t : ℝ)
    (hm : 0 ≤ m) (hm' : m ≤ 1/2)
    (ha : 0 ≤ a) (ha' : a ≤ m) (hb : 0 ≤ b) (hb' : b ≤ m)
    (hc : 0 ≤ c) (hc' : c ≤ m) (hd : 0 ≤ d) (hd' : d ≤ m)
    (ht : 0 ≤ t) (ht' : t ≤ 1)
    (hInsert : 2*(m+t) ≤ a^2+b^2+c^2+d^2+t^2) :
    t = 0 ∧ (m = 0 ∨ m = 1/2) := by
  have h1 := square_mono_nonnegative ha ha'
  have h2 := square_mono_nonnegative hb hb'
  have h3 := square_mono_nonnegative hc hc'
  have h4 := square_mono_nonnegative hd hd'
  have hp : 0 ≤ m*(1-2*m) := by
    apply mul_nonneg <;> linarith
  have hq : 0 ≤ t*(2-t) := by
    apply mul_nonneg <;> linarith
  have htzero : t = 0 := by
    by_contra hne
    have htpos : 0 < t := lt_of_le_of_ne ht (Ne.symm hne)
    have hqpos : 0 < t*(2-t) := by
      apply mul_pos <;> linarith
    nlinarith only [h1,h2,h3,h4,hp,hqpos,hInsert]
  refine ⟨htzero, ?_⟩
  by_cases hz : m = 0
  · exact Or.inl hz
  · right
    by_contra hh
    have hmp : 0 < m := lt_of_le_of_ne hm (Ne.symm hz)
    have hml : m < 1/2 := lt_of_le_of_ne hm' hh
    have hpp : 0 < m*(1-2*m) := by
      apply mul_pos <;> linarith
    nlinarith only [h1,h2,h3,h4,hpp,hq,hInsert]

/-! ## 3. Trace and sign algebra of the rigidity proof (Section 4) -/

lemma diagonal_zero (a b c d e : ℝ)
    (htr : a+b+c+d+e ≤ 0)
    (hab : 0 ≤ a+b) (hac : 0 ≤ a+c) (had : 0 ≤ a+d) (hae : 0 ≤ a+e)
    (hbc : 0 ≤ b+c) (hbd : 0 ≤ b+d) (hbe : 0 ≤ b+e)
    (hcd : 0 ≤ c+d) (hce : 0 ≤ c+e) (hde : 0 ≤ d+e) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0 := by
  -- All ten pair sums are nonnegative and sum to four times the trace.
  have hab0 : a+b = 0 := by linarith only [htr,hab,hac,had,hae,hbc,hbd,hbe,hcd,hce,hde]
  have hac0 : a+c = 0 := by linarith only [htr,hab,hac,had,hae,hbc,hbd,hbe,hcd,hce,hde]
  have had0 : a+d = 0 := by linarith only [htr,hab,hac,had,hae,hbc,hbd,hbe,hcd,hce,hde]
  have hae0 : a+e = 0 := by linarith only [htr,hab,hac,had,hae,hbc,hbd,hbe,hcd,hce,hde]
  have hbc0 : b+c = 0 := by linarith only [htr,hab,hac,had,hae,hbc,hbd,hbe,hcd,hce,hde]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith only [hab0,hac0,had0,hae0,hbc0]

lemma root_pair_nonnegative (a b s : ℝ)
    (hp : 0 ≤ a+b+2*s) (hm : 0 ≤ a+b-2*s) : 0 ≤ a+b := by
  linarith

lemma off_diagonal_zero (s : ℝ) (hp : 0 ≤ 2*s) (hm : 0 ≤ -2*s) : s = 0 := by
  linarith

-- Extract the four coefficients by evaluating the sign polynomial at ±1.
lemma sign_coefficients_zero (a b c d : ℝ)
    (hpp : a+b+c+d = 0) (hpm : a+b-c-d = 0)
    (hmp : a-b+c-d = 0) (hmm : a-b-c+d = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith only [hpp,hpm,hmp,hmm]

lemma three_pair_sums_zero (a b c : ℝ)
    (hab : a+b = 0) (hac : a+c = 0) (hbc : b+c = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith only [hab,hac,hbc]

/-! ## 4. Exhaustive modulo-eight certificates for intact lines
Fin 8 arithmetic is modulo 8. These are small finite propositions, not
floating-point tests or samples of random configurations.
-/

abbrev safe4 (a : Fin 8) : Prop := a ≠ 0 ∧ a ≠ 1
abbrev safe5 (a : Fin 8) : Prop := a ≠ 0

-- One safe coordinate j <= 4, fifth coordinate initially zero.
theorem line_j_safe : ∀ a : Fin 8, safe4 a →
    ∀ n : Fin 8, safe4 (a+n) ∨ safe5 n := by
  decide

theorem line_j_two_safe : ∀ a : Fin 8, safe4 a →
    ∃ n : Fin 8, safe4 (a+n) ∧ safe5 n := by
  decide

-- Only the fifth coordinate is safe. One sign of e5 ± ei works throughout.
theorem line_fifth_safe : ∀ s b : Fin 8, safe5 s → ¬ safe4 b →
    (∀ n : Fin 8, safe5 (s+n) ∨ safe4 (b+n)) ∨
    (∀ n : Fin 8, safe5 (s+n) ∨ safe4 (b-n)) := by
  decide

theorem line_fifth_two_safe : ∀ s b : Fin 8,
    (∃ n : Fin 8, safe5 (s+n) ∧ safe4 (b+n)) ∧
    (∃ n : Fin 8, safe5 (s+n) ∧ safe4 (b-n)) := by
  decide

/-! ## 5. Statistical scalar certificate (Section 6)
The probability and point-process measure theory is not formalized here.
-/

lemma positive_diffuse_limit (p : ℝ) (hp : 0 < p) (hp' : p < 1) :
    0 < 49*p*(1-p)/(16384-7*p) := by
  have hnum : 0 < 49*p*(1-p) := by
    apply mul_pos
    · positivity
    · linarith
  have hden : 0 < 16384-7*p := by linarith
  exact div_pos hnum hden

lemma diffuse_at_half :
    (49*(1/2 : ℝ)*(1-1/2))/(16384-7*(1/2 : ℝ)) = 49/65522 := by
  norm_num

/-! ## 6. Unproved global targets (statements, NOT assumed lemmas)
The following definitions are propositions to be established in a later
formalization. Defining a proposition does not prove it or add an axiom.
-/

def PackingTarget : Prop := ∀ mark : ZVec → Bool, isPacking (packingCenters mark)

def SaturationTarget : Prop := ∀ mark : ZVec → Bool, isSaturated (packingCenters mark)

-- Future work: finite-periodic contact graph, trace-zero strain cone,
-- cross-polytope rigidity and gluing, lift to actual continuous motions,
-- stationary Bernoulli point process, and number-variance lower bound.
-- No statement of unrestricted infinite-system strict jamming is assumed.

end D5Jamming
