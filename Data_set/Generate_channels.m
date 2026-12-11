function data=Generate_channels(sys)
if nargin<1, sys=struct; end
defaults=struct('Nt',64,'K',4,'userAnglesDeg',[-60 -40 40 60], ...
    'willieAngleDeg',10,'pathCount',10,'distanceUserM',[110 117 92 105], ...
    'distanceWillieM',102,'pathLossInterceptDb',61.4,'pathLossExponent',2, ...
    'shadowStdDb',5.8,'willieCovariance','sampled_path_power','trials',1,'seed',20261208);
names=fieldnames(defaults);
for k=1:numel(names)
    if ~isfield(sys,names{k}), sys.(names{k})=defaults.(names{k}); end
end
assert(sys.trials>=1 && sys.trials==fix(sys.trials));
assert(numel(sys.userAnglesDeg)==sys.K && numel(sys.distanceUserM)==sys.K);
assert(strcmp(sys.willieCovariance,'sampled_path_power'));
stream=RandStream('mt19937ar','Seed',sys.seed);
M=sys.pathCount; T=sys.trials; Nt=sys.Nt;
h_bk=complex(zeros(Nt,sys.K,T));
var_hw=complex(zeros(Nt,Nt,T));
b=(pi/2/Nt)/sqrt(8);
centers=(1/180*pi).*[sys.userAnglesDeg sys.willieAngleDeg];
distances=[sys.distanceUserM sys.distanceWillieM];
for trial=1:T
    shadow=sys.shadowStdDb*randn(stream,1);
    for k=1:sys.K+1
        loss=sys.pathLossInterceptDb+10*sys.pathLossExponent*log10(distances(k))+shadow;
        u=rand(stream,M,1)-0.5;
        angles=centers(k)*ones(M,1)-b*sign(u).*log(1-2*abs(u));
        for j=1:M
            beta=sqrt(10^(-0.1*loss))*sqrt(0.5)*(randn(stream,1,1)+1i*randn(stream,1,1));
            a=exp(1i*pi*(0:Nt-1)'*sin(angles(j)));
            if k<=sys.K
                h_bk(:,k,trial)=h_bk(:,k,trial)+sqrt(Nt/M)*beta/sqrt(Nt)*a;
            else
                h=sqrt(Nt/M)*beta*(a/sqrt(Nt));
                var_hw(:,:,trial)=var_hw(:,:,trial)+h*h';
            end
        end
    end
end
data=struct('h_bk',h_bk,'var_hw',var_hw,'config',sys);
end
