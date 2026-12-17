import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination

/- Exact algebra for the componentwise three-soliton argument.
   These are supporting lemmas, not a formalization of the geometric proof. -/
namespace PC90204
variable {K : Type*} [Field K]

def pole (f : K → K) (s t : K) :=
  f (s+t) * f (-s) * f (-t) + f (-s-t) * f s * f t

theorem quadratic_pole (s t : K) :
    pole (fun x => (1+x)^2-1) s t = 2*s^2*t^2*(s+t)^2 := by
  unfold pole
  ring

theorem cubic_pole (s t : K) :
    pole (fun x => (1+x)^3-(1+x)) s t =
      -6*s^2*t^2*(s+t)^2*(s^2+s*t+t^2-3) := by
  unfold pole
  ring

theorem odd_leading (s t b : K) :
    2*b*(s*t-s*(s+t)-t*(s+t)) = -2*b*(s^2+s*t+t^2) := by ring

theorem cubic_sign_product (a b c : K) :
    ((a+b+c)^3-(a^3+b^3+c^3)) * ((a-b)^3-(a^3-b^3)) *
      ((a-c)^3-(a^3-c^3)) * ((b-c)^3-(b^3-c^3)) =
      -81 * (a*b*c)^2 * (a^2-b^2) * (a^2-c^2) * (b^2-c^2) := by ring

theorem hyperbola_phase (s t : K) (hs : s ≠ 0) (ht : t ≠ 0) :
    (s-t)^2 * ((s-t)*(1/s-1/t)-1) * (s^2+s*t+t^2) +
    (s-t)^2 * (s^2-s*t+t^2) * ((s+t)*(1/s+1/t)-1) = 0 := by
  field_simp
  ring

theorem first_correction (s t : K) (hs : s ≠ 0) (ht : t ≠ 0)
    (hu : s+t ≠ 0) :
    (s+t)^3*s^3*t^3*(1/(s+t)-1/s-1/t) =
      -s^2*t^2*(s+t)^2*(s^2+s*t+t^2) := by
  field_simp
  ring

theorem shallow_water_factor (s t : K) :
    ((s-t)^2+1)*(s*(t^2+1)-t*(s^2+1)) -
      (s-t)*(s^2+1)*(t^2+1) = -s*t*(s-t)*(s^2-s*t+t^2+3) := by ring

theorem seventh_second_a (a c : K) :
    13222720*a^2-728752*a*(-4*a)-1008608*(-4*a)^2+61048728*c-3479106087 =
      81*(753688*c-42951927) := by ring

theorem seventh_second_b (a c : K) :
    419564880*a^2-3341720*a*(-4*a)-27058235*(-4*a)^2+1509101280*c-177153556032 =
      864*(1746645*c-205038838) := by ring

variable [CharZero K]

theorem unique_center (a b c : K) (ha : b+c = 4*a) (hb : a+c = 4*b) :
    a = b := by linear_combination (hb-ha)/5


theorem pole_elimination (d g : K)
    (h₁ : 6*d-18 = 0) (h₂ : -12*d-15*g+36 = 0) : g = 0 := by
  linear_combination -(2*h₁+h₂)/15

theorem linear_system (a b : K)
    (h₁ : 274*a-185*b = 0) (h₂ : 1027*a-701*b = 0) : a = 0 ∧ b = 0 := by
  constructor
  · linear_combination (701*h₁-185*h₂)/2079
  · linear_combination (1027*h₁-274*h₂)/2079

theorem type_one (c : K) (h₁ : 32*c+891 = 0)
    (h₂ : 15*c+704 = 0) : False := by
  have h : (9163 : K) = 0 := by linear_combination 32*h₂-15*h₁
  norm_num at h

theorem type_seven (c : K) (h₁ : 753688*c-42951927 = 0)
    (h₂ : 1746645*c-205038838 = 0) : False := by
  have h : (1746645*42951927 - 753688*205038838 : K) = 0 := by
    linear_combination 753688*h₂-1746645*h₁
  norm_num at h

theorem degree_exclusion (d i j k : ℤ) (hd : 14 ≤ d)
    (hi : d - 4 ≤ 2*i) (hj : d - 4 ≤ 2*j) (hk : d - 4 ≤ 2*k)
    (hs : i+j+k ≤ d) : False := by omega

/- Four-product derivative for the positive first sign.
   Each pair stores its value and first variation. -/
private def mulJ (a b : ℤ × ℤ) : ℤ × ℤ :=
  (a.1*b.1, a.1*b.2 + a.2*b.1)

private def prodJ (f : ℤ → ℤ → ℤ → ℤ × ℤ) (u v a b c d : ℤ) : ℤ × ℤ :=
  mulJ (mulJ (f (u+a+c) (v+b+d) 1) (f (u-a) (v-b) 1))
       (mulJ (f (u-c) (v-d) 1) (f (a-c) (b-d) 0))

-- Y is four times the original ordinate. H4(x,Y)=4^3 H(x,Y/4).
private def H4 (x y dy : ℤ) : ℤ × ℤ :=
  let z := x*y
  (x^2*(z-4)^2*(z-12), x^3*(z-4)*(3*z-28)*dy)

private def hyp (a b : ℤ) : ℤ :=
  (prodJ H4 1 4 (2*a) (2*a) (4*b) b).2

set_option maxRecDepth 4096 in
set_option maxHeartbeats 800000 in
theorem doubled_hyperbola :
    (hyp 1 1 + hyp 1 (-1) + hyp (-1) 1 + hyp (-1) (-1))*256 =
      10969495627545 * 4^11 := by decide +kernel

private def FJ (x y dy : ℤ) : ℤ × ℤ := (x^3-y,-dy)
private def TJ (i : Nat) (x y dy : ℤ) : ℤ × ℤ :=
  let t := (x^3-4*y, -4*dy)
  let h := (x^3+2*y, 2*dy)
  match i with
  | 1 => (x,0)
  | 3 => h
  | 5 => mulJ (x^2,0) t
  | 7 => mulJ (x,0) (mulJ t h)
  | 9 => mulJ t (x^6+28*x^3*y+16*y^2, (28*x^3+32*y)*dy)
  | _ => (y,dy)

private def linearTerm (i : Nat) (a b : ℤ) : ℤ × ℤ :=
  let prodAt := fun f => prodJ f 1 1 (2*a) (8*a) (4*b) (64*b)
  let g := prodAt FJ
  let h := prodAt (TJ i)
  (g.2*h.1,g.1*h.2)

private def row (i : Nat) : ℤ × ℤ :=
  let a := linearTerm i 1 1
  let b := linearTerm i 1 (-1)
  let c := linearTerm i (-1) 1
  let d := linearTerm i (-1) (-1)
  (a.1+b.1+c.1+d.1, a.2+b.2+c.2+d.2)

set_option maxRecDepth 4096 in
set_option maxHeartbeats 1500000 in
theorem integral_cubic_rows :
    row 1 = (6220800,0) ∧
    row 3 = (-2635*2015539200,-4608*2015539200) ∧
    row 5 = (-10415*5877312307200,-54272*5877312307200) ∧
    row 7 = (-5149555*47606229688320000,-31745536*47606229688320000) ∧
    row 9 = (-212534153035*1681261607672709120000,-1560667015168*1681261607672709120000) ∧
    row 0 = (5852528640,0) := by decide +kernel

-- A pair (u,v) represents u+v*r with r^2=7*r-1.
private def mulR (a b : ℤ × ℤ) : ℤ × ℤ :=
  (a.1*b.1-a.2*b.2,a.1*b.2+a.2*b.1+7*a.2*b.2)
private def plusR (a b : ℤ × ℤ) : ℤ × ℤ := (a.1+b.1,a.2+b.2)
private abbrev JR := (ℤ × ℤ) × (ℤ × ℤ)
private def mulJR (a b : JR) : JR :=
  (mulR a.1 b.1, plusR (mulR a.1 b.2) (mulR a.2 b.1))
private def rowR (a b : ℤ) : JR :=
  let g := prodJ FJ 1 1 (2*a) (8*a) (4*b) (64*b)
  let f := fun (x y dy : ℤ) => ((x^3,y),(0,dy))
  let t := mulJR (mulJR (f (1+2*a+4*b) (1+8*a+64*b) 1) (f (1-2*a) (1-8*a) 1))
                 (mulJR (f (1-4*b) (1-64*b) 1) (f (2*a-4*b) (8*a-64*b) 0))
  (mulR (g.2,0) t.1, mulR (g.1,0) t.2)

private def plusJR (a b : JR) : JR := (plusR a.1 b.1, plusR a.2 b.2)
set_option maxRecDepth 4096 in
set_option maxHeartbeats 800000 in
theorem quadratic_extension_row :
    plusJR (plusJR (rowR 1 1) (rowR 1 (-1))) (plusJR (rowR (-1) 1) (rowR (-1) (-1))) =
      ((-1015*403107840,7360*403107840),(192*403107840,-2112*403107840)) := by
  decide +kernel

omit [CharZero K] in
theorem reduce_quadratic (r a b c d : K) (h : r^2=7*r-1) :
    (a+b*r)*(c+d*r) = (a*c-b*d)+(a*d+b*c+7*b*d)*r := by
  linear_combination b*d*h

end PC90204
