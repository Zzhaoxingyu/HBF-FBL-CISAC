function Main_beampattern
root=fileparts(mfilename('fullpath'));
addpath(root); Setup;
cases={'FDBF','HBF_Nrf4','HBF_Nrf8','HBF_B1','HBF_B5', ...
    'TSI_Nrf4','TSI_Nrf8','TSII_Nrf4','TSII_Nrf8','TSI_B1','TSI_B5','TSII_B1','TSII_B5'};
for k=1:numel(cases)
    Solve_case(cases{k});
end
Plot_Beampattern_continuous_Nrf4;
Plot_Beampattern_continuous_Nrf8;
Plot_Beampattern_1bit;
Plot_Beampattern_5bit;
end
