
function R=analysis_error(data,cfg)
% Residual metrics, opposite slopes, temperature phases and time selection.
N=data.Ntime;
e=data.D_pred-data.D_meas;

R.RMSE=sqrt(mean(e.^2));
R.MAE=mean(abs(e));
R.Bias=mean(e);
R.r=safe_corr(data.D_meas,data.D_pred);
R.maxAbsError=max(abs(e));
R.residual=e;

R.rollingRMSE=sqrt(movmean( ...
    e.^2,cfg.error.rollingRMSamples));
R.measuredSmooth=movmean( ...
    data.D_meas,cfg.error.smoothSamples);
R.predictedSmooth=movmean( ...
    data.D_pred,cfg.error.smoothSamples);

R.measuredSlope=gradient( ...
    R.measuredSmooth,data.tSec);
R.predictedSlope=gradient( ...
    R.predictedSmooth,data.tSec);

mTh=cfg.error.slopeThresholdFrac*max(abs(R.measuredSlope));
pTh=cfg.error.slopeThresholdFrac*max(abs(R.predictedSlope));

opposite=(R.measuredSlope.*R.predictedSlope<0) & ...
    abs(R.measuredSlope)>mTh & ...
    abs(R.predictedSlope)>pTh;

starts=find(diff([false;opposite])==1);
ends=find(diff([opposite;false])==-1);

for k=1:numel(starts)
    if ends(k)-starts(k)+1 < ...
            cfg.error.minOppositeRunSamples
        opposite(starts(k):ends(k))=false;
    end
end

R.oppositeMask=opposite;
R.oppositeFraction=mean(opposite);

%% Thermal phases (selected sensor temperatures)
meanDT=mean(data.dT,2);
rate=gradient( ...
    movmean(meanDT,cfg.error.smoothSamples),data.tSec);

threshold=cfg.error.temperatureSlopeThresholdFrac * ...
    max(abs(rate));

mask={rate>threshold, ...
      rate<-threshold, ...
      abs(rate)<=threshold};

phaseNames=[ ...
    "MeanTempRising"; ...
    "MeanTempFalling"; ...
    "MeanTempStable"];

num=zeros(3,1);
rm=NaN(3,1);
bias=rm;
corrV=rm;

for i=1:3
    idx=mask{i};
    num(i)=nnz(idx);

    if num(i)>0
        ee=e(idx);
        rm(i)=sqrt(mean(ee.^2));
        bias(i)=mean(ee);

        corrV(i)=safe_corr( ...
            data.D_meas(idx),data.D_pred(idx));
    end
end

R.phaseTable=table( ...
    phaseNames,num,rm,bias,corrV, ...
    'VariableNames',{'ThermalPhase', ...
    'NumberOfSamples','RMSE','Bias','Corr'});

%% Time selection: manual, auto or both
mode=lower(cfg.select.mode);

if ~any(strcmp(mode,{'manual','auto','both'}))
    error('Time selection must be manual, auto, or both.');
end

manualRows=[];
manualWhy=strings(0,1);

if any(strcmp(mode,{'manual','both'}))
    rows=cfg.select.manualRows(:);

    if any(~isfinite(rows) | rows~=round(rows) | ...
            rows<1 | rows>N)
        error('Manual rows must be integers between 1 and %d.',N);
    end

    manualRows=rows;
    manualWhy=repmat( ...
        "Manual sample row",numel(rows),1);

    if ~isempty(cfg.select.manualTimesSec) && ...
            ~data.hasRealTime
        error('Manual times in seconds require a real time column.');
    end

    for t=cfg.select.manualTimesSec(:).'
        if ~isfinite(t) || ...
                t<data.tSec(1) || t>data.tSec(end)
            error('Manual time %.3f s is outside measured range.',t);
        end

        [~,j]=min(abs(data.tSec-t));
        manualRows(end+1,1)=j;
        manualWhy(end+1,1)="Manual time [s]";
    end
end

autoRows=[];
autoWhy=strings(0,1);

if any(strcmp(mode,{'auto','both'}))
    candidates=[];
    reasons=strings(0,1);

    if any(opposite)
        score=abs(R.measuredSlope)+abs(R.predictedSlope);
        score(~opposite)=-Inf;
        [~,j]=max(score);

        candidates(end+1)=j;
        reasons(end+1,1)="Opposite slope";
    end

    [~,j]=max(abs(e));
    candidates(end+1)=j;
    reasons(end+1,1)="Maximum absolute error";

    [~,j]=max(e);
    candidates(end+1)=j;
    reasons(end+1,1)="Maximum overestimate";

    [~,j]=min(e);
    candidates(end+1)=j;
    reasons(end+1,1)="Maximum underestimate";

    important=abs(data.D_meas)> ...
        0.15*max(abs(data.D_meas));

    if any(important)
        score=abs(e);
        score(~important)=Inf;
        [~,j]=min(score);

        candidates(end+1)=j;
        reasons(end+1,1)="Good agreement";
    end

    [~,j]=max(R.measuredSmooth);
    candidates(end+1)=j;
    reasons(end+1,1)="Measured maximum";

    [~,j]=min(R.measuredSmooth);
    candidates(end+1)=j;
    reasons(end+1,1)="Measured minimum";

    [~,j]=max(R.predictedSmooth);
    candidates(end+1)=j;
    reasons(end+1,1)="Predicted maximum";

    [~,j]=min(R.predictedSmooth);
    candidates(end+1)=j;
    reasons(end+1,1)="Predicted minimum";

    extra=unique(round(linspace( ...
        1,N,max(3,5*cfg.select.nAuto))));

    candidates=[candidates extra];
    reasons=[reasons; ...
        repmat("Time coverage",numel(extra),1)];

    for k=1:numel(candidates)
        j=candidates(k);

        if isempty(autoRows) || ...
                all(abs(autoRows-j) >= ...
                cfg.select.minGapSamples)
            autoRows(end+1,1)=j;
            autoWhy(end+1,1)=reasons(k);
        end

        if numel(autoRows)>=cfg.select.nAuto
            break;
        end
    end
end

[rows,first]=unique( ...
    [manualRows(:);autoRows(:)],'sorted');

reasons=[manualWhy(:);autoWhy(:)];

R.selectedRows=rows;
R.selectedReasons=reasons(first);

R.selectedTable=table( ...
    rows,data.tSec(rows),data.tPlot(rows), ...
    data.D_meas(rows),data.D_pred(rows), ...
    e(rows),R.selectedReasons, ...
    'VariableNames',{'SampleIndex','TimeSec','PlotX', ...
    'Measured','Predicted','Residual','Reason'});

R.timeTable=table( ...
    (1:N).',data.tSec,data.tPlot, ...
    data.D_meas,data.D_pred,e, ...
    R.rollingRMSE,opposite, ...
    'VariableNames',{'SampleIndex','TimeSec','PlotX', ...
    'Measured','Predicted','Residual', ...
    'RollingRMSE','OppositeSlope'});
end

function r=safe_corr(x,y)
r=NaN;

if numel(x)>=3 && std(x)>0 && std(y)>0
    cc=corrcoef(x,y);
    r=cc(1,2);
end
end
