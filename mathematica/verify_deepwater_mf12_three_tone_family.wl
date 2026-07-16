(* Verify the MF12 target-pole structure for generic coalescing three-tone families. *)

ClearAll["Global`*"];

projectRoot = DirectoryName[DirectoryName[$InputFileName]];
documentsRoot = DirectoryName[projectRoot];
mfSource = FileNameJoin[{documentsRoot, "stokes_wave_definition",
  "stokes_hamiltonian_phase", "mathematica",
  "18_madsen_fuhrman_two_tone_elevation_check.wl"}];

If[! FileExistsQ[mfSource],
  Print["FAIL: MF12 symbolic source is unavailable: ", mfSource];
  Exit[1]
];

Get[mfSource];

epsMagnitudes = {1/50, 1/60, 1/80, 1/100, 1/120, 1/160, 1/200};
families = {
  <|"name" -> "{0,1,2}", "slopes" -> {0, 1, 2}|>,
  <|"name" -> "{-1,0,2}", "slopes" -> {-1, 0, 2}|>,
  <|"name" -> "{0,2,5}", "slopes" -> {0, 2, 5}|>
};

mfTripleSample[slopes_, e_] := Module[{ka, kb, kc, modes},
  {ka, kb, kc} = 1 + slopes e;
  modes = {
    mode[Sqrt[ka], ka], mode[Sqrt[kb], kb], mode[-Sqrt[kc], -kc]
  };
  N[{
    FullSimplify[Limit[g3Transfer[modes[[1]], modes[[2]], modes[[3]], h]/(2 h^2), h -> Infinity]],
    FullSimplify[Limit[-mu3Transfer[modes[[1]], modes[[2]], modes[[3]], h]/(2 h^2), h -> Infinity]]
  }, 35]
];

analyzeFamily[family_] := Module[
  {slopes, targetSlope, samples, fit, etaMinus, psiMinus, etaPlus, psiPlus,
   residual, detuning, result},
  slopes = family["slopes"];
  targetSlope = slopes[[1]] + slopes[[2]] - slopes[[3]];
  samples = ({#, mfTripleSample[slopes, -#], mfTripleSample[slopes, #]} & /@ epsMagnitudes);
  fit[side_, column_] := Module[{signedEps, values, design},
    signedEps = side epsMagnitudes;
    values = Table[signedEps[[q]]^2 samples[[q, If[side < 0, 2, 3], column]],
      {q, Length[signedEps]}];
    design = Transpose@Table[signedEps^power, {power, 0, 4}];
    LeastSquares[design, values]
  ];
  etaMinus = fit[-1, 1]; psiMinus = fit[-1, 2];
  etaPlus = fit[1, 1]; psiPlus = fit[1, 2];
  (* g/omega_s=(1+targetSlope eps)^(-1/2)=1-targetSlope eps/2+... *)
  residual[eta_, psi_] := N[{
    psi[[1]] - eta[[1]],
    psi[[2]] - eta[[2]] + targetSlope eta[[1]]/2
  }, 10];
  detuning = Series[
    Sqrt[1 + slopes[[1]] eps] + Sqrt[1 + slopes[[2]] eps]
      - Sqrt[1 + slopes[[3]] eps] - Sqrt[1 + targetSlope eps],
    {eps, 0, 3}
  ];
  result = <|
    "name" -> family["name"], "targetSlope" -> targetSlope,
    "detuning" -> detuning,
    "minusPole" -> {etaMinus[[1 ;; 2]], psiMinus[[1 ;; 2]]},
    "plusPole" -> {etaPlus[[1 ;; 2]], psiPlus[[1 ;; 2]]},
    "minusResidual" -> residual[etaMinus, psiMinus],
    "plusResidual" -> residual[etaPlus, psiPlus]
  |>;
  Print["family slopes = ", result["name"], ", target slope = ", targetSlope];
  Print["  detuning = ", result["detuning"]];
  Print["  pole below {eta,psi} = ", result["minusPole"], ", residual = ", result["minusResidual"]];
  Print["  pole above {eta,psi} = ", result["plusPole"], ", residual = ", result["plusResidual"]];
  result
];

Print["Deep-water MF12 generic three-tone target-pole verification"];
results = analyzeFamily /@ families;
allResiduals = Flatten[Join[#["minusResidual"], #["plusResidual"]] & /@ results];

If[Max[Abs[allResiduals]] > 10^-5,
  Print["FAIL: one or more extracted poles do not satisfy the target free-mode relation."];
  Exit[1]
];

Print["FLAG: only the divergent target-mode principal part is fixed."];
Print["FLAG: finite target-free-mode content is intentionally left unspecified."];
Print["PASS: all tested generic three-tone MF12 poles are target linear-mode surface pairs."];
