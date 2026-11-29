import Std

namespace Fans
structure M where
  a : Int
  b : Int
  d : Int
  n : Int
deriving Inhabited
structure V where
  x : Int
  y : Int
deriving Inhabited

def sector (z : M) : Bool := decide
  (0 < z.n ∧ 0 ≤ z.n+z.a ∧ 0 ≤ z.n-z.a ∧ 0 ≤ z.n+z.d ∧ 0 ≤ z.n-z.d ∧
  z.b*z.b ≤ (z.n+z.a)*(z.n+z.d) ∧ z.b*z.b ≤ (z.n-z.a)*(z.n-z.d))

def glue (p q : M) (u : V) : Bool := decide
  ((p.a*u.x+p.b*u.y)*q.n=(q.a*u.x+q.b*u.y)*p.n ∧
   (p.b*u.x+p.d*u.y)*q.n=(q.b*u.x+q.d*u.y)*p.n)
def distinctAxes (p q : M) : Bool := decide ((p.a-p.d)*q.b ≠ (q.a-q.d)*p.b)

def two : Array M := #[
 ⟨-784,165,2464,2475⟩,
 ⟨-29701,20416,19019,37125⟩,
 ⟨-1631,1856,1729,3375⟩,
 ⟨0,15,224,225⟩]
def twoRays : Array V := #[
 ⟨0,-1⟩,
 ⟨1,1⟩,
 ⟨0,1⟩,
 ⟨-1,-1⟩]
def twelve : Array M := #[
 ⟨7305141,7397376,-10920011,13576992⟩,
 ⟨36492937,37052416,-54731127,67884960⟩,
 ⟨59168393,25714688,-49062263,67884960⟩,
 ⟨62230153,25714688,-49062263,67884960⟩,
 ⟨21499529,5349376,-59244919,67884960⟩,
 ⟨297481,303104,64009,526240⟩,
 ⟨38375049,39100416,14882441,67884960⟩,
 ⟨38342281,39165952,14751369,67884960⟩,
 ⟨37768841,39452672,14608009,67884960⟩,
 ⟨38188681,39452672,14608009,67884960⟩,
 ⟨37615241,39165952,14464649,67884960⟩,
 ⟨56629,57344,15669,105248⟩]
def twelveRays : Array V := #[
 ⟨3,0⟩,
 ⟨2,1⟩,
 ⟨1,2⟩,
 ⟨0,3⟩,
 ⟨-1,2⟩,
 ⟨-2,1⟩,
 ⟨-3,0⟩,
 ⟨-2,-1⟩,
 ⟨-1,-2⟩,
 ⟨0,-3⟩,
 ⟨1,-2⟩,
 ⟨2,-1⟩]

def glued (ms : Array M) (rs : Array V) : Bool :=
  (List.range ms.size).all fun i => glue ms[(i+ms.size-1)%ms.size]! ms[i]! rs[i]!

theorem interpolatesTwo : glued two twoRays = true := by decide
theorem interpolatesTwelve : glued twelve twelveRays = true := by decide
theorem sectorTwo : (List.range two.size).all (fun i => sector two[i]!) = true := by decide
theorem sectorTwelve : (List.range twelve.size).all (fun i => sector twelve[i]!) = true := by decide
theorem nonseparable : distinctAxes two[0]! two[1]! && distinctAxes twelve[0]! twelve[1]! = true := by decide
theorem exactExtrema :
    (two[3]!.n-two[3]!.a)*(two[3]!.n-two[3]!.d)=two[3]!.b*two[3]!.b ∧
    (two[1]!.n+two[1]!.a)*(two[1]!.n+two[1]!.d)=two[1]!.b*two[1]!.b := by decide
#print axioms interpolatesTwo
#print axioms interpolatesTwelve
#print axioms sectorTwo
#print axioms sectorTwelve
#print axioms nonseparable
#print axioms exactExtrema
end Fans
