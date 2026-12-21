
function R=analysis_CR(data)
% C/R definition from GA_sensor_placement_explorer_3d_new.m.
Ssum=sum(data.Sd_rel);
Sabs=sum(abs(data.Sd_rel));

s=data.s;
gamma=sqrt(sum(s.^2));
sigma=sum(abs(s));

gammaMax=sqrt((Ssum^2+Sabs^2)/2);
gammaMin=abs(Ssum)/sqrt(398);

R.C=(sigma-abs(Ssum))/(Sabs-abs(Ssum)+eps);
R.R=(gammaMax-gamma)/(gammaMax-gammaMin+eps);

R.Gamma=gamma;
R.Sigma=sigma;
R.Ssum=Ssum;
R.Sabs=Sabs;
R.GammaMin=gammaMin;
R.GammaMax=gammaMax;
end
