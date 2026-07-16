(* Deep-water MF12 pole extraction for the k1 + k2 - k3 target branch. *)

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

(* A one-parameter coalescing three-tone family. The target is k1+k2-k3. *)
tripleModes[e_] := {
  mode[Sqrt[1], 1],
  mode[Sqrt[1 + e], 1 + e],
  mode[-Sqrt[1 + 2 e], -(1 + 2 e)]
};

mfTripleSample[e_] := Module[{modes},
  modes = tripleModes[e];
  N[{
    FullSimplify[Limit[g3Transfer[modes[[1]], modes[[2]], modes[[3]], h]/(2 h^2), h -> Infinity]],
    FullSimplify[Limit[-mu3Transfer[modes[[1]], modes[[2]], modes[[3]], h]/(2 h^2), h -> Infinity]]
  }, 40]
];

epsMagnitudes = {1/40, 1/50, 1/60, 1/80, 1/100, 1/120, 1/160, 1/200};
samplePairs = ({#, mfTripleSample[-#], mfTripleSample[#]} & /@ epsMagnitudes);

fitOneSidedSeries[side_, column_] := Module[{signedEps, scaledValues, design},
  signedEps = side epsMagnitudes;
  scaledValues = Table[
    signedEps[[q]]^2 samplePairs[[q, If[side < 0, 2, 3], column]],
    {q, Length[signedEps]}
  ];
  design = Transpose@Table[signedEps^power, {power, 0, 4}];
  LeastSquares[design, scaledValues]
];

etaSeriesMinus = fitOneSidedSeries[-1, 1];
psiSeriesMinus = fitOneSidedSeries[-1, 2];
etaSeriesPlus = fitOneSidedSeries[1, 1];
psiSeriesPlus = fitOneSidedSeries[1, 2];
etaFitMinus = etaSeriesMinus[[1 ;; 2]];
psiFitMinus = psiSeriesMinus[[1 ;; 2]];
etaFitPlus = etaSeriesPlus[[1 ;; 2]];
psiFitPlus = psiSeriesPlus[[1 ;; 2]];

(* ks=1-e, so g/omega_s=(1-e)^(-1/2)=1+e/2+... *)
freeModeResidual[etaFit_, psiFit_] := N[{
  psiFit[[1]] - etaFit[[1]],
  psiFit[[2]] - etaFit[[2]] - etaFit[[1]]/2
}, 12];

freeModeResidualMinus = freeModeResidual[etaFitMinus, psiFitMinus];
freeModeResidualPlus = freeModeResidual[etaFitPlus, psiFitPlus];
detuningSeries = Series[1 + Sqrt[1 + eps] - Sqrt[1 + 2 eps] - Sqrt[1 - eps], {eps, 0, 4}];

Print["Deep-water MF12 three-tone target-pole extraction: k1+k2-k3"];
Print["detuning series = ", detuningSeries];
Print["eta Laurent pole below r=1 {-2,-1} = ", etaFitMinus];
Print["psi Laurent pole below r=1 {-2,-1} = ", psiFitMinus];
Print["free-mode residual below r=1 {-2,-1} = ", freeModeResidualMinus];
Print["finite part below r=1 {eta,psi} = ", {etaSeriesMinus[[3]], psiSeriesMinus[[3]]}];
Print["eta Laurent pole above r=1 {-2,-1} = ", etaFitPlus];
Print["psi Laurent pole above r=1 {-2,-1} = ", psiFitPlus];
Print["free-mode residual above r=1 {-2,-1} = ", freeModeResidualPlus];
Print["finite part above r=1 {eta,psi} = ", {etaSeriesPlus[[3]], psiSeriesPlus[[3]]}];
Print["STATUS: pole removal defines a finite instantaneous MF12 representative."];
Print["FLAG: a finite target-free-mode convention remains intentionally unspecified."];

If[Max[Abs[Join[freeModeResidualMinus, freeModeResidualPlus]]] > 10^-5,
  Print["FAIL: fitted MF12 pole does not satisfy the linear target-mode relation."];
  Exit[1]
];

Print["PASS: the extracted three-tone MF12 Laurent pole is a target linear-mode surface pair."];
