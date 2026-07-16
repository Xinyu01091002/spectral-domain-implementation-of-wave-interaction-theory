(* Deep-water MF12 pole extraction for the 2 theta1 - theta2 target branch. *)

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

epsMagnitudes = {1/40, 1/50, 1/60, 1/80, 1/100, 1/120, 1/160, 1/200};

mfSample[eps_] := Module[{r},
  r = 1 + eps;
  N[{
    FullSimplify[Limit[mfCoefficient[1, r, h], h -> Infinity]],
    FullSimplify[Limit[mfPsiCoefficient[1, r, h], h -> Infinity]]
  }, 40]
];

samplePairs = ({#, mfSample[-#], mfSample[#]} & /@ epsMagnitudes);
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

freeModeResidual[etaFit_, psiFit_] := N[{
  psiFit[[1]] - etaFit[[1]],
  psiFit[[2]] - etaFit[[2]] - etaFit[[1]]/2
}, 12];
freeModeResidualMinus = freeModeResidual[etaFitMinus, psiFitMinus];
freeModeResidualPlus = freeModeResidual[etaFitPlus, psiFitPlus];
regularizedSamples = Table[
  Module[{side, e, etaPole, psiPole, full},
    side = If[q <= Length[epsMagnitudes], -1, 1];
    e = side epsMagnitudes[[Mod[q - 1, Length[epsMagnitudes]] + 1]];
    full = mfSample[e];
    etaPole = If[side < 0, etaFitMinus[[1]]/e^2 + etaFitMinus[[2]]/e,
      etaFitPlus[[1]]/e^2 + etaFitPlus[[2]]/e];
    psiPole = If[side < 0, psiFitMinus[[1]]/e^2 + psiFitMinus[[2]]/e,
      psiFitPlus[[1]]/e^2 + psiFitPlus[[2]]/e];
    {e, full[[1]] - etaPole, full[[2]] - psiPole}
  ],
  {q, 2 Length[epsMagnitudes]}
];
detuningSeries = Series[Sqrt[1 - eps] + Sqrt[1 + eps] - 2, {eps, 0, 4}];

Print["Deep-water MF12 target-pole extraction (high-precision numerical Laurent fit)"];
Print["detuning series = ", detuningSeries];
Print["paired samples {abs(eps), minus {eta,psi}, plus {eta,psi}} = ", samplePairs];
Print["eta Laurent pole fit below r=1 {-2,-1} = ", etaFitMinus];
Print["psi Laurent pole fit below r=1 {-2,-1} = ", psiFitMinus];
Print["free-mode residual below r=1 {-2,-1} = ", freeModeResidualMinus];
Print["finite eta, psi part below r=1 = ", {etaSeriesMinus[[3]], psiSeriesMinus[[3]]}];
Print["eta Laurent pole fit above r=1 {-2,-1} = ", etaFitPlus];
Print["psi Laurent pole fit above r=1 {-2,-1} = ", psiFitPlus];
Print["free-mode residual above r=1 {-2,-1} = ", freeModeResidualPlus];
Print["finite eta, psi part above r=1 = ", {etaSeriesPlus[[3]], psiSeriesPlus[[3]]}];
Print["pole-subtracted samples {eps, eta, psi} = ", regularizedSamples];

If[Max[Abs[Join[freeModeResidualMinus, freeModeResidualPlus]]] > 10^-5,
  Print["FAIL: fitted MF12 pole does not satisfy the linear target-mode relation."];
  Exit[1]
];

Print["PASS: the extracted MF12 Laurent pole is a target linear-mode surface pair."];
