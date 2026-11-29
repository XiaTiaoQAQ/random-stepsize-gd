import Std

namespace RareEndpoint

/-- Homogeneous geometric sum with the base written as the sum of two integers. -/
def geom (z b : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => (z+b)^n + z*geom z b n

private theorem mulAssoc (a b c : Nat) : (a*b)*c=a*(b*c) := by
  induction c with
  | zero => rfl
  | succ n ih => rw [Nat.mul_succ, Nat.mul_succ, Nat.mul_add, ih]

private theorem leftComm (a b c : Nat) : a*(b*c)=b*(a*c) := by
  rw [← mulAssoc, Nat.mul_comm a b, mulAssoc]

/-- Clears denominators in the triangular weight and geometric tail sums. -/
theorem geometricMass (z b n : Nat) :
    b*geom z b n + z^n = (z+b)^n := by
  induction n with
  | zero =>
    change b*0+1=1
    rw [Nat.mul_zero]
  | succ n ih =>
    change b*((z+b)^n + z*geom z b n) + z^(n+1) = (z+b)^(n+1)
    calc
      _ = b*(z+b)^n + z*(b*geom z b n + z^n) := by
        rw [Nat.pow_succ, Nat.mul_add, Nat.mul_add z, leftComm b z,
            Nat.mul_comm (z^n) z, Nat.add_assoc]
      _ = b*(z+b)^n + z*(z+b)^n := by rw [ih]
      _ = (z+b)^(n+1) := by
        rw [Nat.pow_succ, Nat.mul_add, Nat.mul_comm b, Nat.mul_comm z, Nat.add_comm]

/-- In the curvature interval the lower rational enclosure of log 2 already
    makes the per-step improvement strict, including the finite error budget. -/
theorem finalMargin :
    25*3*((3*1000+4*693)*2^20-(32+20*14)*1000) >
       (54:Nat)*8*1000*2^20 := by decide

#print axioms geometricMass
#print axioms finalMargin
end RareEndpoint
