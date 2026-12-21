
function R=analysis_dynamics(data,cfg,er)
% Lag correlation, extrema matching, opposite intervals and windows.
N=data.Ntime;
m=er.measuredSmooth;
p=er.predictedSmooth;

%% Cross-correlation
maxLag=min(cfg.dynamics.maxLagSamples,N-3);
lags=(-maxLag:maxLag).';
rho=NaN(numel(lags),1);

for j=1:numel(lags)
    lag=lags(j);

    if lag>=0
        x=m(1:N-lag);
        y=p(1+lag:N);
    else
        x=m(1-lag:N);
        y=p(1:N+lag);
    end

    if numel(x)>=max(3,ceil( ...
            cfg.dynamics.minOverlapFraction*N)) && ...
            std(x)>0 && std(y)>0

        x=x-mean(x);
        y=y-mean(y);
        rho(j)=sum(x.*y)/sqrt( ...
            sum(x.^2)*sum(y.^2));
    end
end

valid=rho;
valid(~isfinite(valid))=-Inf;

if all(~isfinite(rho))
    R.bestLagSamples=NaN;
    R.bestCorrelation=NaN;
else
    [R.bestCorrelation,idx]=max(valid);
    R.bestLagSamples=lags(idx);
end

R.bestLagSeconds=NaN;

if data.hasRealTime
    R.bestLagSeconds= ...
        R.bestLagSamples*median(diff(data.tSec));
end

R.lagTable=table(lags,rho, ...
    'VariableNames',{'LagSamples','Correlation'});

%% Local maxima and minima
type=strings(0,1);
mr=zeros(0,1);
pr=mr;

for signType=[1 -1]
    a=local_peaks( ...
        signType*m, ...
        cfg.dynamics.peakNeighborhood, ...
        cfg.dynamics.peakProminenceFrac);

    b=local_peaks( ...
        signType*p, ...
        cfg.dynamics.peakNeighborhood, ...
        cfg.dynamics.peakProminenceFrac);

    used=false(numel(b),1);

    for k=1:numel(a)
        if isempty(b)
            break;
        end

        ds=abs(b-a(k));
        ds(used)=Inf;
        [dist,j]=min(ds);

        if dist>cfg.dynamics.peakMatchSamples
            continue;
        end

        used(j)=true;
        mr(end+1,1)=a(k);
        pr(end+1,1)=b(j);

        if signType==1
            type(end+1,1)="Maximum";
        else
            type(end+1,1)="Minimum";
        end
    end
end

lagSeconds=NaN(size(mr));

if data.hasRealTime
    lagSeconds=data.tSec(pr)-data.tSec(mr);
end

R.peakTable=table( ...
    type,mr,pr,pr-mr,lagSeconds, ...
    'VariableNames',{'Type','MeasuredRow', ...
    'PredictedRow','DelaySamples','DelaySeconds'});

R.peakCount=height(R.peakTable);

%% Opposite movement intervals
mask=er.oppositeMask;
starts=find(diff([false;mask])==1);
ends=find(diff([mask;false])==-1);

mChange=data.D_meas(ends)-data.D_meas(starts);
pChange=data.D_pred(ends)-data.D_pred(starts);

R.oppositeTable=table( ...
    (1:numel(starts)).',starts,ends, ...
    data.tSec(starts),data.tSec(ends), ...
    mChange,pChange,pChange-mChange, ...
    'VariableNames',{'IntervalID','StartRow', ...
    'EndRow','StartTimeSec','EndTimeSec', ...
    'MeasuredChange','PredictedChange', ...
    'ChangeDifference'});

%% Selected time windows
windows=select_windows(data,cfg,er.selectedRows);
nWins=size(windows,1);

winID=(1:nWins).';
r1=windows(:,1);
r2=windows(:,2);

rmse=NaN(nWins,1);
bias=rmse;
r=rmse;

windowID=zeros(0,1);
sensorID=windowID;
deltaT=windowID;
deltaC=windowID;
totalVar=windowID;

for k=1:nWins
    a=windows(k,1);
    b=windows(k,2);
    rows=a:b;

    e=data.D_pred(rows)-data.D_meas(rows);
    rmse(k)=sqrt(mean(e.^2));
    bias(k)=mean(e);

    if numel(rows)>=3 && ...
            std(data.D_pred(rows))>0 && ...
            std(data.D_meas(rows))>0
        rr=corrcoef(data.D_pred(rows),data.D_meas(rows));
        r(k)=rr(1,2);
    end

    dtemp=(data.dT(b,:)-data.dT(a,:)).';
    dc=(data.contributions(b,:)- ...
        data.contributions(a,:)).';
    tv=sum(abs(diff( ...
        data.contributions(rows,:),1,1)),1).';

    n=numel(data.sensorIDs);

    windowID=[windowID;repmat(k,n,1)];
    sensorID=[sensorID;data.sensorIDs];
    deltaT=[deltaT;dtemp];
    deltaC=[deltaC;dc];
    totalVar=[totalVar;tv];
end

R.windowTable=table( ...
    winID,r1,r2,rmse,bias,r, ...
    'VariableNames',{'WindowID','StartRow', ...
    'EndRow','RMSE','Bias','Corr'});

R.windowSensorTable=table( ...
    windowID,sensorID,deltaT,deltaC,totalVar, ...
    'VariableNames',{'WindowID','SensorID', ...
    'DeltaTemperatureChange','DeltaContribution', ...
    'TotalContributionVariation'});
end

function peaks=local_peaks(y,halfWin,promFrac)
y=y(:);
n=numel(y);
peaks=zeros(0,1);

if n<3
    return;
end

candidates=find( ...
    y(2:n-1)>y(1:n-2) & ...
    y(2:n-1)>=y(3:n))+1;

minProm=promFrac*(max(y)-min(y));

for k=1:numel(candidates)
    j=candidates(k);

    l=max(1,j-halfWin);
    r=min(n,j+halfWin);

    prominence=min( ...
        y(j)-min(y(l:j)), ...
        y(j)-min(y(j:r)));

    if prominence>0 && prominence>=minProm
        peaks(end+1,1)=j;
    end
end
end

function windows=select_windows(data,cfg,rows)
N=data.Ntime;

switch lower(cfg.dynamics.windowMode)
    case 'selected'
        c=rows(1:min( ...
            numel(rows),cfg.dynamics.maxWindows));

        windows=[ ...
            max(1,c-cfg.dynamics.halfWindowSamples), ...
            min(N,c+cfg.dynamics.halfWindowSamples)];

    case 'manual_rows'
        windows=cfg.dynamics.manualWindowsRows;

    case 'manual_seconds'
        if ~data.hasRealTime
            error('Seconds windows require real times.');
        end

        sec=cfg.dynamics.manualWindowsSec;

        if size(sec,2)~=2
            error('manualWindowsSec must have two columns.');
        end

        windows=zeros(size(sec));

        for k=1:size(sec,1)
            [~,windows(k,1)]=min( ...
                abs(data.tSec-sec(k,1)));
            [~,windows(k,2)]=min( ...
                abs(data.tSec-sec(k,2)));
        end

    otherwise
        error('Unknown dynamics.windowMode.');
end

if isempty(windows)
    windows=zeros(0,2);
    return;
end

if size(windows,2)~=2 || ...
        any(~isfinite(windows(:))) || ...
        any(windows(:)~=round(windows(:))) || ...
        any(windows(:,1)<1) || ...
        any(windows(:,2)>N) || ...
        any(windows(:,2)<=windows(:,1))
    error(['Invalid time windows. ' ...
        'Start/end rows must be ordered and valid.']);
end

windows=windows(1:min( ...
    size(windows,1),cfg.dynamics.maxWindows),:);
end
