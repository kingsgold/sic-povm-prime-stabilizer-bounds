import Init

/- Exponent bookkeeping for the ordinary and wrapped coefficients.
   L and R are the unshifted exponents after extracting r-powers.
   The two possible positive remainders of a number in [1,2n)
   are distinguished explicitly, including the endpoint n. -/
namespace Six

def PosResidue (n x y : Nat) : Prop :=
  0 < y ∧ y ≤ n ∧ (x = y ∨ x = n + y)

theorem selectMoment {n i a b : Nat}
    (hi : 0 < i)
    (congr : a + b + i = n ∨ a + b + i = 2*n)
    (survives : n ≤ a+b) :
    a + b + i = 2*n ∧ a+b < 2*n := by
  omega

theorem balancedWindow {n D i u v L R l r : Nat}
    (hL : L + u = n + D) (hR : R + v + D = n)
    (hl : PosResidue n L l) (hr : PosResidue n R r)
    (deg : u + v = i) :
    (l + r + i = 2*n ↔ D ≤ u) := by
  unfold PosResidue at *
  omega

theorem balancedNoWrap {n i L R l r : Nat}
    (hi : 0 < i) (total : L + R + i = n)
    (hl : PosResidue n L l) (hr : PosResidue n R r) :
    l + r < n := by
  unfold PosResidue at *
  omega

theorem excessLow {n D i u v L R l r : Nat}
    (hL : L + u = n + D) (hR : R + v + D = 2*n)
    (hl : PosResidue n L l) (hr : PosResidue n R r)
    (deg : u + v = i) (small : i < D) (other : i + D < n) :
    l + r + i = n := by
  unfold PosResidue at *
  omega

theorem excessWrap {n D i u v L R l r : Nat}
    (hL : L + u = n + D) (hR : R + v + D = 2*n)
    (hl : PosResidue n L l) (hr : PosResidue n R r)
    (deg : u + v = n + i) :
    (l + r + i = 2*n ↔ D ≤ u ∧ u ≤ D + i) := by
  unfold PosResidue at *
  omega

theorem cutRows {h m j k : Nat} (hj : j < h) (hk : m < k) :
    m*h + j < k*h := by
  have hb := Nat.mul_le_mul_right h (Nat.succ_le_of_lt hk)
  rw [Nat.succ_mul] at hb
  omega

def Edge (x y m : Nat) : Prop :=
  x + m ≤ y ∧ y ≤ 5 ∧ y + m ≤ x + 6 ∧ m ≤ 3

theorem classify {a b c d : Nat} (ab : a ≤ b) (cd : c ≤ d)
    (b5 : b ≤ 5) (d5 : d ≤ 5)
    (he : (a+b) % 6 = (c+d) % 6)
    (orient : a+b > c+d ∨ (a+b = c+d ∧ c ≤ a)) :
    (Edge c b (a-c) ∧ c + (a-c) = a ∧ b + (a-c) = d) ∨
    (Edge d b (a-d) ∧ d + (a-d) = a ∧ b + (a-d) = 6+c ∧ d < a) := by
  unfold Edge
  omega

theorem recover {x y m : Nat} (edge : Edge x y m) :
    x+m ≤ 5 ∧
    ((y+m < 6 ∧ x ≤ y+m ∧ x+m+y = x+(y+m)) ∨
     (6 ≤ y+m ∧ y+m-6 ≤ x ∧ x+m+y = (y+m-6)+x+6 ∧ x < x+m)) := by
  unfold Edge at *
  omega

#print axioms selectMoment
#print axioms balancedWindow
#print axioms balancedNoWrap
#print axioms excessLow
#print axioms excessWrap
#print axioms cutRows
#print axioms classify
#print axioms recover
end Six
