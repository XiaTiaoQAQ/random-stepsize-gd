import Std

/- Exact finite algebra for the normalized template.
   Matrices are scaled by 100. For M = I ± A, positivity of the
   leading minor and nonnegativity of its determinant suffice. -/
namespace Quadrants

def diagonals : List (Int × Int) :=
  [(52,25),(-52,25),(-52,-25),(52,-25)]

def principal (a d e : Int) : Bool :=
  decide (0 < 100+e*a ∧ 0 < 100+e*d ∧
          0 ≤ (100+e*a)*(100+e*d)-60*60)

theorem eightPSD :
  diagonals.all (fun p => principal p.1 p.2 1 && principal p.1 p.2 (-1)) = true := by
  decide

theorem endpoints : (100-52 : Int)*(100-25)=60*60 := by decide

-- Both eigenvalues ±1 are tight. The low eigenspace of the -- matrix
-- has opposite-sign coordinates and cannot lie in the open -- quadrant.
theorem endpointVectors :
  (52: Int)*5+60*4=100*5 ∧ 60*5+25*4=100*4 ∧
  (-52: Int)*5+60*(-4)=(-100)*5 ∧ 60*5+(-25)*(-4)=(-100)*(-4) := by
  decide

theorem noncommuting : (60: Int)*(52-(-52))≠0 := by decide

theorem antipodalPairs :
  diagonals.all (fun p => decide (2*60*(p.1-p.2) ≠ 0)) = true := by
  decide

-- In |y/x| ≤ 1/7, y' < 0 and the horizontal-to-downward slopes
-- at s=0,1 straddle [-1/4,1/4]. The tangent is >2/5.
theorem minorizationBox :
  (60: Int)*7>125 ∧ 4*(52*7-60)>60*7+125 ∧
  4*(48*7-60)>60*7+125 ∧
  5*(60*48-77*7)>2*(100*50) := by decide

-- The explicitly smoothed gradient differs by at most h*epsilon.
theorem smoothing : (52: Nat)^2+25^2 < 100^2 := by decide

#print axioms eightPSD
#print axioms endpoints
#print axioms endpointVectors
#print axioms noncommuting
#print axioms antipodalPairs
#print axioms minorizationBox
#print axioms smoothing
end Quadrants
