import Std

namespace ClassValue

def unit : Nat := 1000000

/-- A decimal rational square-root interval, certified after clearing the input denominator. -/
def enclosesRoot (a n d : Nat) : Bool := decide
  (d > 0 ∧ d*a^2 ≤ n*unit^2 ∧ n*unit^2 < d*(a+1)^2)

theorem commonRoots :
    enclosesRoot 2374868 141 25 && enclosesRoot 2576819 166 25 = true := by decide

/-- The upper estimate at theta = 4 k/(k-1)^2 for k = 166/25. -/
theorem zeroRadialDrift :
    4*166*25 = (16600 : Nat) ∧ 141^2 = (19881 : Nat) ∧
    19881 < 2*16600 ∧ (16600 : Nat) < 19881 := by decide

theorem upperRoots :
    (enclosesRoot 2170073 (141*16600) (25*19881) &&
     enclosesRoot 1046810 (166*(19881-16600)) (25*19881) &&
     enclosesRoot 2169872 ((19881-16600)*unit^2+2*2170074*1046811*19881)
       (19881*unit^2)) = true := by decide

theorem negativeValueDrift :
    2374869*(2170074+1046811+2169873) < (unit+2576819)^2 := by decide

theorem lowerRoots :
    (enclosesRoot 1679285 141 50 && enclosesRoot 1822086 166 50 &&
     enclosesRoot 2572858 (unit^2+4*1679285*1822086) (2*unit^2)) = true := by decide

theorem positiveValueDrift :
    2374868*(1679285+1822086+2572858) > (unit+2576820)^2 := by decide

/-- Denominators of the shifted Fenchel envelope at beta = 3/5. -/
theorem shiftedEnvelope :
    (5 : Nat)^2 - 3^2 = 16 ∧ 5 - (3 : Nat) = 2 ∧
    8 * (8-1 : Nat)^2 > 12^2 ∧ (1000000 : Nat) < 12*100000 := by decide

#print axioms shiftedEnvelope
#print axioms commonRoots
#print axioms zeroRadialDrift
#print axioms upperRoots
#print axioms negativeValueDrift
#print axioms lowerRoots
#print axioms positiveValueDrift
end ClassValue

