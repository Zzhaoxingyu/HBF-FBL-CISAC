function sys=System_config(Nrf)
sys.Nt=64;
sys.Nrf=Nrf;
sys.K=4;
sys.targetAnglesDeg=[-20 20];
sys.userAnglesDeg=[-60 -40 40 60];
sys.willieAngleDeg=10;
sys.PtDbm=40;
sys.sensingDb=22;
sys.epsilon=0.01;
sys.L=128;
sys.noiseBobDbm=-90;
sys.noiseWillieDbm=-90;
sys.decodingError=1e-5;
sys.minimumRate=3;
end
