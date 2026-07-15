% Three-point high-steepness pilot using the agreed 99.99% complete phase-1
% energy support. This is deliberately a pilot, not the full Akp=0.10:0.20
% sweep.

here = fileparts(mfilename('fullpath'));
akpValues = [0.12,0.15,0.18];
rows = cell(numel(akpValues),1);
for caseIndex=1:numel(akpValues)
    rows{caseIndex} = run_ow3d_alpha8_kd5_energy9999_case( ...
        akpValues(caseIndex));
end
summary = vertcat(rows{:});
writetable(summary,fullfile(here,'outputs', ...
    'energy9999_highsteepness_support_summary.csv'));
plot_energy9999_highsteepness_summary;
