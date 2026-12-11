function Main_SCA_CVX_vs_ADMM
root=fileparts(mfilename('fullpath'));
addpath(root); Setup; Setup_CVX;
sys=System_config(8); alg=SCA_config;
data=load(fullfile(root,'Data_set','Channel.mat'));
model=Prepare_system(sys,data,1);
data=load(fullfile(root,'Data_set','FDBF.mat')); initial=data.initial.F;
result=SCA_validate(initial,model,sys,alg);
save(fullfile(root,'Result','SCA_CVX_vs_ADMM.mat'),'result','-v7.3');
Plot_FDBF_SCA_ADMM_CVX;
assert(result.pass,'Subproblem validation failed; runtime comparison was not started.');
for method={'ADMM','CVX'}
    result=SCA_runtime(initial,model,sys,alg,method{1});
    save(fullfile(root,'Result',['SCA_runtime_' method{1} '.mat']),'result');
end
Plot_FDBF_SCA_ADMM_CVX_runtime;
end
