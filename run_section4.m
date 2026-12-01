function report = run_section4(mode)
% RUN_SECTION4 Recompute Section 4 or verify its saved numerical checkpoints.
% run_section4('all')    full recalculation, including material recovery/Hinf.
% run_section4('verify') inspect the supplied numerical checkpoints only.
if nargin==0, mode='all'; end
mode=validatestring(mode,{'all','verify'});
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'core'),fullfile(root,'benchmark'));
out=fullfile(root,'results');
if ~isfolder(out), mkdir(out); end
expected=fullfile(root,'expected');
diary(fullfile(out,'run_log.txt'));
cleanup=onCleanup(@() diary('off')); %#ok<NASGU>
fprintf('Section 4 numerical package; MATLAB %s; mode %s\n',version,mode);
report=struct('mode',mode,'matlab',version,'timestamp',char(datetime('now')));
if strcmp(mode,'verify')
    d=load(fullfile(expected,'comparison_results.mat'),'benchmark');
    benchmark=d.benchmark;
    d=load(fullfile(expected,'section4_control_results.mat'),'control_result');
    c=d.control_result;
else
    fprintf('1/5 Synthetic branch-parameter recovery (not physical tests)\n');
    local_calibration(root);
    actual=readtable(fullfile(root,'core','results','virtual_metal_rubber_parameter_recovery.csv'));
    saved=readtable(fullfile(expected,'virtual_metal_rubber_parameter_recovery.csv'));
    report.calibration_max_abs_difference=max(abs(actual{:,:}-saved{:,:}),[],'all');
    assert(all(abs(actual{:,:}-saved{:,:}) <= 1e-6*(1+abs(saved{:,:})),'all'),'Parameter recovery checkpoint differs');
    fprintf('2/5 Coupled mechanics and all preload operating points\n');
    par=preload3dof_default_parameters(); par.output_dir=out;
    result=preload3dof_analyze(par);
    save(fullfile(out,'preload_3dof_results.mat'),'result','-v7');
    d=load(fullfile(expected,'preload_3dof_results.mat'),'result');
    for field={'M','C','K','Bu','J0'}
        a=result.preload_scan.(field{1}); b=d.result.preload_scan.(field{1});
        assert(all(abs(a-b)<=1e-8*(1+abs(b)),'all'),'Mechanical checkpoint differs');
    end
    fprintf('3/5 Matched internal model-omission comparison\n');
    local_omission(root);
    actual=readtable(fullfile(out,'matched_model_omission_study.csv'));
    saved=readtable(fullfile(expected,'matched_model_omission_study.csv'));
    assert(isequal(actual.Variant,saved.Variant),'Omission ordering differs');
    assert(all(abs(actual{:,2:end}-saved{:,2:end}) <= 1e-8*(1+abs(saved{:,2:end})),'all'),'Omission checkpoint differs');
    fprintf('4/5 255-candidate structured-FIR/preload selection\n');
    c=preload3dof_section4_control(result);
    control_result=c; %#ok<NASGU>
    save(fullfile(out,'section4_control_results.mat'),'control_result','-v7');
    d=load(fullfile(expected,'section4_control_results.mat'),'control_result');
    report.fir_max_abs_difference=max(abs(c.best.fir_weight-d.control_result.best.fir_weight),[],'all');
    assert(report.fir_max_abs_difference<1e-8,'Structured FIR checkpoint differs');
    assert(all(abs(c.objective_cube-d.control_result.objective_cube)<=1e-8*(1+abs(d.control_result.objective_cube)),'all'),'Selection objective differs');
    ix=[1 2 3 5];
    reference=struct('parameters',c.parameters,'best',c.best,...
        'frequency_metric',c.frequency_metric(ix),'controller_K',{c.controller_K(ix)},...
        'time',struct('reference',c.time.reference,'output',c.time.output(:,:,ix))); %#ok<NASGU>
    save(fullfile(out,'reference_inputs.mat'),'reference','-v7');
    fprintf('5/5 Final-manuscript H-infinity benchmark and 36 paired samples\n');
    benchmark=run_hinf_comparison();
    d=load(fullfile(expected,'comparison_results.mat'),'benchmark');
    actual=benchmark.summary{:,2:end}; saved=d.benchmark.summary{:,2:end};
    report.benchmark_max_abs_difference=max(abs(actual-saved),[],'all');
    assert(all(abs(actual-saved)<=1e-6*(1+abs(saved)),'all'),'Final benchmark checkpoint differs');
end
assert(numel(c.preload_grid)==17 && numel(c.objective_cube)==255);
assert(c.best.preload==620 && c.validation.best_stable);
assert(numel(c.parameters.training_frequency)==82 && numel(c.parameters.validation_frequency)==81);
assert(isequal(size(benchmark.robust.cost),[36 5]));
assert(all(benchmark.robust.radius(:)<1));
assert(all(benchmark.robust.cost(:,5)<benchmark.robust.cost(:,4)));
assert(all(benchmark.summary.PeakVoltage_V<=60+1e-8));
report.selected_preload_N=c.best.preload;
report.nominal_summary=table2struct(benchmark.summary);
report.robust_sample_count=size(benchmark.robust.cost,1);
report.worst_cost_reduction_percent=100*(max(benchmark.robust.cost(:,4))-max(benchmark.robust.cost(:,5)))/max(benchmark.robust.cost(:,4));
report.passed=true;
fid=fopen(fullfile(out,'verification_report.json'),'w');
fprintf(fid,'%s',jsonencode(report,PrettyPrint=true));fclose(fid);
disp(benchmark.summary);
fprintf('PASS: %s mode. Outputs: %s\n',mode,out);
end

function local_calibration(root)
run(fullfile(root,'core','run_virtual_metal_rubber_calibration.m'));
end

function local_omission(root)
run(fullfile(root,'core','run_matched_model_omission_study.m'));
end
