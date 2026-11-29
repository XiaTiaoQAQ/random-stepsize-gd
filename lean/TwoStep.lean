import Std

/- Exact shared-function two-step comparison. Indices 0..5 are the minimizer,
   start, and the two intermediate/terminal pairs of the random branches. -/
namespace TwoStep
set_option maxRecDepth 100000
set_option maxHeartbeats 10000000
abbrev Row := Array Int
abbrev Edge := Nat × Nat × Int
def W : Int := 34025640000
def boundNumer : Int := 2197965000
def terms : List Edge := [
  (0, 1, 7515978690),
  (0, 2, 7019246960),
  (0, 3, 5243564194),
  (0, 4, 7070572245),
  (0, 5, 7176277911),
  (1, 2, 10255570468),
  (1, 3, 18037046),
  (1, 4, 30578823),
  (1, 5, 32517909),
  (2, 1, 2609766588),
  (2, 3, 7771456176),
  (2, 4, 3501238356),
  (2, 5, 3514848612),
  (3, 1, 204153840),
  (3, 2, 115687176),
  (3, 4, 139505124),
  (3, 5, 207556404),
  (4, 1, 3402564),
  (4, 2, 3402564),
  (4, 3, 3402564),
  (4, 5, 10929035568),
  (5, 1, 3402564),
  (5, 2, 3402564),
  (5, 3, 3402564),
  (5, 4, 197348712)]
def K : Array Row := #[
  #[246172080000, -420894806640, -393077829760, -293639594864, -395952045720, -401871563016],
  #[-420894806640, 796113594144, 359133851296, 324027584624, 881960677224, 896599419432],
  #[-393077829760, 359133851296, 1919345521632, 1201342652832, -214123352520, -223174172760],
  #[-293639594864, 324027584624, 1201342652832, 767578844928, -8288645904, -11813702208],
  #[-395952045720, 881960677224, -214123352520, -8288645904, 1192040661504, 1213182338256],
  #[-401871563016, 896599419432, -223174172760, -11813702208, 1213182338256, 1235796397248]]

def positions (v : Row) : Row :=
  let x := 28*v[0]!
  let y := x-32*v[1]!
  let z := x-52*v[1]!
  #[0,x,y,y-63*v[2]!,z,z-42*v[4]!]

-- Twice 28 W times the scalar residual Gram form.
def evaluation (v : Row) : Int :=
  let x := positions v
  let g : Row := #[0,v[1]!,v[2]!,v[3]!,v[4]!,v[5]!]
  terms.foldl (fun s (i,j,w) =>
      s+w*(2*g[j]!*(x[i]!-x[j]!) + 28*(g[i]!-g[j]!)^2))
    (2*28*boundNumer*v[0]!^2)

def flow (k : Nat) : Int :=
  terms.foldl (fun s (i,j,w) => s+(if i==k then w else 0)-(if j==k then w else 0)) 0

def recordsOK : Bool :=
  terms.length == 25 && terms.all (fun (i,j,w) => i<6 && 0<j && j<6 && i != j && w≥0) &&
  1192*boundNumer == 77*W && flow 0 == W && flow 1 == 0 && flow 2 == 0 &&
  11*flow 3 == -4*W && flow 4 == 0 && 11*flow 5 == -7*W

def basis (i : Nat) : Row := (Array.mkArray 6 0).set! i 1
def coeffOK (i j : Nat) : Bool :=
  if i==j then 2*evaluation (basis i) == K[i]![i]!
  else 2*evaluation ((basis i).set! j 1) == K[i]![i]!+2*K[i]![j]!+K[j]![j]!

def nullOK (i : Nat) : Bool :=
  (List.range 6).foldl (fun s j => s+K[i]![j]!*(if j==0 then 596 else 77)) 0 == 0

def pd : Nat → (Nat → Nat → Int) → Bool
  | 0, _ => true
  | n+1, a => a 0 0 > 0 && pd n (fun i j =>
      a 0 0*a (i+1) (j+1) - a (i+1) 0*a 0 (j+1))

def hu : Bool :=
  let yn : Int := 28*596-(32+63)*77
  let zn : Int := 28*596-(52+42)*77
  let value := fun t : Int => 2*77*t-28*77^2
  yn≥28*77 && zn≥28*77 &&
   1192*(4*value yn+7*value zn) == 77*11*2*28*596^2

-- Rectangle endpoints are integers in grid units D, with four outward lower bounds.
def D : Nat := 2^22
def safeBox (a b c d : Nat) : Bool :=
  let gap := fun l u => max (l-D) (D-u)
  10000*D ≥ 1318*(D+2*(b+d)) ||
  10000*(gap a b)^2*(gap c d)^2 ≥ 1318*D^4 ||
  10000*(c-D)^2 ≥ 1318*(D+b)^2 ||
  10000*(a-D)^2 ≥ 1318*D*(D+2*d)

def cover : Nat → Nat → Nat → Nat → Nat → Nat
  | 0,_,_,_,_ => 0
  | n+1,a,b,c,d =>
    if safeBox a b c d then 1 else
    let join := fun l r => if l==0 || r==0 then 0 else l+r
    if b-a ≥ d-c then
      let m := (a+b)/2
      if a<m && m<b then join (cover n a m c d) (cover n m b c d) else 0
    else
      let m := (c+d)/2
      if c<m && m<d then join (cover n a b c m) (cover n a b m d) else 0

theorem weightsAndFlow : recordsOK = true := by decide
theorem scalarQuadratic :
  (List.range 6).all (fun i => (List.range 6).all (fun j =>
    K[i]![j]! == K[j]![i]! && coeffOK i j)) = true := by decide
theorem kernelVector : (List.range 6).all nullOK = true := by decide
theorem positiveRestriction : pd 5 (fun i j => K[i+1]![j+1]!) = true := by decide
theorem huberAttains : hu = true := by decide
theorem deterministicCover : cover 23 0 (4*D) 0 (4*D) = 73 := by decide
theorem strictSeparation : (77:Nat)*10000 < 659*1192 := by decide
#print axioms weightsAndFlow
#print axioms scalarQuadratic
#print axioms kernelVector
#print axioms positiveRestriction
#print axioms huberAttains
#print axioms deterministicCover
#print axioms strictSeparation
end TwoStep
