import Std

/- An independent integer reconstruction of the two-iterate separation.
   The Gram basis is current position, current centered gradient, next scaled gradient.
   Every parameter and every Bernstein coefficient is cleared of denominators. -/
namespace AnglePair
set_option maxHeartbeats 0
set_option maxRecDepth 200000

structure Vec where
  x : Int
  y : Int
  z : Int

structure Mat where
  a : Int
  b : Int
  c : Int
  d : Int
  e : Int
  f : Int

def add (p q : Mat) : Mat :=
  ⟨p.a+q.a,p.b+q.b,p.c+q.c,p.d+q.d,p.e+q.e,p.f+q.f⟩
def mul (n : Int) (p : Mat) : Mat :=
  ⟨n*p.a,n*p.b,n*p.c,n*p.d,n*p.e,n*p.f⟩
def sub (p q : Mat) : Mat := add p (mul (-1) q)

def pair (p q : Vec) : Mat :=
  ⟨2*p.x*q.x,p.x*q.y+q.x*p.y,p.x*q.z+q.x*p.z,
   2*p.y*q.y,p.y*q.z+q.y*p.z,2*p.z*q.z⟩

def negDef (p : Mat) : Bool := decide
  (p.a < 0 ∧ p.a*p.d > p.b*p.b ∧
   p.a*p.d*p.f+2*p.b*p.c*p.e-p.a*p.e*p.e-p.d*p.c*p.c-p.f*p.b*p.b < 0)

def psd (a b d : Int) : Bool := decide (0 ≤ a ∧ 0 ≤ d ∧ b*b ≤ a*d)

def weighted (w : Array Int) (a s : Int) : Mat :=
  let q : Int := 40160
  let t := a+s
  let x : Vec := ⟨q,0,0⟩
  let g : Vec := ⟨0,q,0⟩
  let v : Vec := ⟨0,0,q⟩
  let y : Vec := ⟨s,-q,0⟩
  let dis : Vec := ⟨s-t,-q,0⟩
  let dif : Vec := ⟨0,-t,q⟩
  let xx := pair x x
  let gg := pair g g
  let yy := pair y y
  let vv := pair v v
  let dx := sub xx gg
  let dy := sub yy vv
  let dc := sub (pair dis dis) (pair dif dif)
  let scalars := add (mul w[0]! dx) (add (mul w[1]! dy) (mul w[2]! dc))
  let symmetric := add (mul (t*t) dx) (mul (q*q) (add dy dc))
  let turn := mul (2*t*q) (sub (pair x v) (pair y g))
  let tria := add (mul (w[3]!+w[4]!) symmetric) (mul (w[3]!-w[4]!) turn)
  let first := add (mul (2500*w[5]!) gg)
    (add (mul (4709*w[7]!-2209*w[5]!) xx) (mul (5000*w[6]!) (pair x g)))
  let second := add (mul (2500*w[8]!) vv)
    (add (mul (4100*w[10]!-1600*w[8]!) yy) (mul (5000*w[9]!) (pair y v)))
  add (mul 2500 (add (mul (q*q) scalars) tria)) (mul (q*q) (add first second))

def bern (i : Nat) (lo mid hi : Mat) : Mat :=
  if i == 0 then mul 2 lo else if i == 2 then mul 2 hi
  else sub (sub (mul 4 mid) lo) hi

def box (i j : Nat) (w : Array Int) : Bool :=
  let a : Int := 56160+510*(Int.ofNat i)
  let s : Int := 32128+1004*(Int.ofNat j)
  let nonneg := (List.range 5).all fun k => decide (0 ≤ w[k]!)
  let row := fun (u : Int) (b : Nat) =>
    bern b (weighted w u s) (weighted w u (s+502)) (weighted w u (s+1004))
  nonneg && psd w[5]! w[6]! w[7]! && psd w[8]! w[9]! w[10]! &&
    (List.range 3).all (fun h => (List.range 3).all (fun k =>
      negDef (bern h (row a k) (row (a+255) k) (row (a+510) k)) ))

def weights0 : Array (Array Int) := #[
  #[0,15436,1010,0,4380,48107,-4678,457,25049,11808,5569],
  #[0,15171,855,0,4398,49036,-4589,432,24607,11641,5510],
  #[0,14914,707,0,4411,49941,-4520,411,24181,11470,5443],
  #[0,14664,566,0,4419,50822,-4470,395,23771,11298,5372],
  #[0,14419,431,0,4423,51681,-4439,383,23375,11123,5296],
  #[0,14179,303,0,4423,52519,-4427,375,22993,10949,5216],
  #[0,13944,181,0,4419,53337,-4434,371,22623,10774,5134],
  #[0,13711,66,0,4412,54136,-4458,369,22264,10601,5050]]

theorem strip0 : (List.range 8).all (fun j => box 0 j (weights0[j]!)) = true := by decide
#print axioms strip0

def weights1 : Array (Array Int) := #[
  #[0,15445,1001,0,4342,48238,-4670,454,24981,11769,5547],
  #[0,15179,847,0,4360,49164,-4582,429,24540,11603,5489],
  #[0,14922,700,0,4373,50066,-4513,409,24116,11433,5423],
  #[0,14671,560,0,4381,50944,-4464,393,23707,11261,5352],
  #[0,14426,427,0,4385,51801,-4433,381,23312,11088,5276],
  #[0,14186,300,0,4385,52636,-4422,373,22931,10914,5197],
  #[0,13950,179,0,4382,53451,-4428,369,22562,10740,5115],
  #[0,13717,65,0,4376,54247,-4453,368,22204,10567,5032]]

theorem strip1 : (List.range 8).all (fun j => box 1 j (weights1[j]!)) = true := by decide
#print axioms strip1

def weights2 : Array (Array Int) := #[
  #[0,15454,992,0,4304,48368,-4662,451,24913,11731,5526],
  #[0,15188,839,0,4322,49291,-4575,427,24473,11565,5468],
  #[0,14930,694,0,4335,50190,-4506,407,24050,11396,5403],
  #[0,14678,555,0,4343,51066,-4457,391,23643,11225,5332],
  #[0,14433,423,0,4348,51920,-4427,379,23249,11052,5256],
  #[0,14192,297,0,4348,52752,-4416,372,22869,10879,5178],
  #[0,13955,178,0,4345,53565,-4422,367,22501,10706,5097],
  #[0,13722,64,0,4339,54358,-4447,366,22145,10534,5014]]

theorem strip2 : (List.range 8).all (fun j => box 2 j (weights2[j]!)) = true := by decide
#print axioms strip2

def weights3 : Array (Array Int) := #[
  #[0,15462,983,0,4266,48497,-4655,449,24846,11693,5506],
  #[0,15195,832,0,4284,49418,-4568,424,24407,11528,5447],
  #[0,14937,688,0,4298,50314,-4500,404,23985,11360,5382],
  #[0,14685,550,0,4306,51187,-4451,389,23579,11189,5312],
  #[0,14439,419,0,4311,52038,-4421,378,23187,11017,5237],
  #[0,14197,294,0,4312,52868,-4410,370,22808,10845,5159],
  #[0,13960,176,0,4309,53678,-4417,365,22441,10673,5078],
  #[0,13727,63,0,4304,54469,-4441,364,22086,10501,4996]]

theorem strip3 : (List.range 8).all (fun j => box 3 j (weights3[j]!)) = true := by decide
#print axioms strip3

def weights4 : Array (Array Int) := #[
  #[0,15469,974,0,4229,48626,-4647,446,24779,11656,5485],
  #[0,15202,824,0,4247,49544,-4560,422,24342,11491,5427],
  #[0,14943,681,0,4261,50437,-4493,402,23921,11323,5362],
  #[0,14691,545,0,4270,51307,-4445,387,23516,11153,5292],
  #[0,14444,415,0,4275,52156,-4415,376,23125,10982,5218],
  #[0,14202,292,0,4276,52983,-4404,368,22747,10810,5140],
  #[0,13965,174,0,4274,53791,-4411,364,22382,10639,5060],
  #[0,13731,62,0,4269,54579,-4436,363,22028,10469,4978]]

theorem strip4 : (List.range 8).all (fun j => box 4 j (weights4[j]!)) = true := by decide
#print axioms strip4

def weights5 : Array (Array Int) := #[
  #[0,15476,965,0,4192,48754,-4640,444,24712,11618,5465],
  #[0,15208,817,0,4211,49669,-4553,419,24276,11454,5407],
  #[0,14949,675,0,4225,50560,-4486,400,23857,11287,5343],
  #[0,14696,540,0,4234,51427,-4438,385,23453,11118,5273],
  #[0,14449,411,0,4239,52273,-4409,374,23063,10947,5199],
  #[0,14206,289,0,4240,53098,-4398,366,22687,10776,5121],
  #[0,13968,172,0,4239,53903,-4405,362,22322,10606,5042],
  #[0,13734,62,0,4234,54688,-4430,361,21969,10436,4960]]

theorem strip5 : (List.range 8).all (fun j => box 5 j (weights5[j]!)) = true := by decide
#print axioms strip5

def weights6 : Array (Array Int) := #[
  #[0,15482,956,0,4156,48882,-4632,441,24646,11581,5444],
  #[0,15214,810,0,4175,49794,-4546,417,24212,11418,5387],
  #[0,14954,669,0,4189,50682,-4480,398,23794,11251,5323],
  #[0,14701,535,0,4198,51546,-4432,383,23391,11083,5253],
  #[0,14453,408,0,4204,52389,-4403,372,23002,10913,5180],
  #[0,14210,286,0,4205,53212,-4392,365,22627,10743,5103],
  #[0,13972,171,0,4204,54014,-4400,360,22264,10573,5024],
  #[0,13737,61,0,4199,54797,-4425,359,21912,10404,4942]]

theorem strip6 : (List.range 8).all (fun j => box 6 j (weights6[j]!)) = true := by decide
#print axioms strip6

def weights7 : Array (Array Int) := #[
  #[0,15487,948,0,4121,49009,-4625,438,24581,11544,5424],
  #[0,15219,802,0,4140,49918,-4540,415,24147,11382,5367],
  #[0,14958,663,0,4154,50803,-4473,396,23730,11216,5303],
  #[0,14705,531,0,4163,51665,-4426,381,23329,11048,5234],
  #[0,14457,404,0,4169,52505,-4397,370,22942,10879,5161],
  #[0,14214,284,0,4171,53325,-4387,363,22567,10709,5085],
  #[0,13975,169,0,4170,54125,-4394,359,22205,10540,5006],
  #[0,13740,60,0,4166,54906,-4419,358,21854,10372,4925]]

theorem strip7 : (List.range 8).all (fun j => box 7 j (weights7[j]!)) = true := by decide
#print axioms strip7

end AnglePair
