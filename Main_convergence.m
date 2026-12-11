function Main_convergence
root=fileparts(mfilename('fullpath'));
addpath(root); Setup;
cases={'FDBF','HBF_Nrf4','HBF_Nrf6','HBF_Nrf8','HBF_B1','HBF_B3','HBF_B5'};
for k=1:numel(cases)
    Solve_case(cases{k});
end
Plot_converge_FDBF_1;
Plot_converge_FDBF_2;
Plot_converge_HBF_continues_1;
Plot_converge_HBF_continues_2;
Plot_converge_HBF_discrete_1;
Plot_converge_HBF_discrete_2;
end
