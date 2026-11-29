import Std

/- Exact rational comparisons in the planar stable-jump construction.
   The probability limits and integral identities are proved in paper/scales.tex. -/
namespace StableScale

theorem tangentCoefficients :
    ([-52,52] : List Int).all (fun a =>
      ([-25,25] : List Int).all (fun d => decide (27*27 ≤ (a-d)*(a-d)))) = true := by decide

theorem antipodalGap :
    (2*60*60 : Int)*20000 ≥ 729*10000 ∧
    (27*27 : Int)*20000 = 2*729*10000 := by decide

theorem flipMargin :
    (729*128*128*16*16 : Int) - 20000*16*16 > 9*20000*128*128 ∧
    (3*128 : Int) - 8*16 = 2*128 := by decide

theorem driftLoss : (44*44 : Int) < 18*18*6 := by decide

theorem planarGain :
    (3*3*4 : Int) > 3*3*3 ∧
    (9*36 : Int) - 18*8 = 5*36 ∧
    (5*2304 : Int) > 8*128 ∧ (64*36 : Int) = 2304 := by decide

theorem massBound : (2*(4+4*2) : Int) = 24 := by decide

#print axioms tangentCoefficients
#print axioms antipodalGap
#print axioms flipMargin
#print axioms driftLoss
#print axioms planarGain
#print axioms massBound
/-- Cleared first/second-moment and prefix constants for the critical Pareto bands. -/
theorem criticalBandProbabilities :
    (27*3000:Nat) > 9*7168+16*3 ∧
    4*2*128*7 = (7168:Nat) ∧ 4*3*8 = (16:Nat)*2*3 := by decide

#print axioms criticalBandProbabilities
/-- Integer comparisons in the thinned quadratic law and its octave tail. -/
theorem thinnedLawMargins :
    16^8 < (2:Nat)*15^8 ∧ 9^4 < (2:Nat)*8^4 ∧
    4*(8*3^2+2*8^3) < (164:Nat)*3^3 ∧
    16+3+72+164 ≤ (32:Nat)*16 ∧
    8*512 = (2:Nat)^12 ∧ 2^15*2^11 = (2:Nat)^26 ∧
    3^9 < (2:Nat)^28 := by decide

#print axioms thinnedLawMargins
/-- Capped mass and threshold margins for the separated first-flip windows. -/
theorem confidenceWindowMargins :
    8*16 < (256:Nat) ∧ 4*64 = (256:Nat) ∧
    4-1 > (2:Nat) ∧ 2*4 = (8:Nat) := by decide

#print axioms confidenceWindowMargins
end StableScale
