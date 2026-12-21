
function R=analysis_comparison(cfg,ax,core,rep)
% Three representative GA placements vs three baselines.

Ns=core.Nsensor;
n=cfg.sensorCount;

idsConv=cfg.compare.conventionalIDs(:);
validate_ids(idsConv,n,Ns,'Conventional');

savedRNG=rng;
rng(cfg.compare.randomSeed,'twister');
idsRandom=randperm(Ns,n).';
rng(savedRNG);

names={};
idsCell={};
metrics=cell(numel(rep)+3,1);

T=table( ...
    (1:core.Ntime).',core.tSec, ...
    core.tPlot,core.measured.(ax), ...
    'VariableNames',{'SampleIndex','TimeSec', ...
    'PlotX','Measured'});

%% GA representative placements
for k=1:numel(rep)
    name=rep(k).name;
    p=rep(k).D_pred;
    e=p-core.measured.(ax);

    metrics{k}=metric_row( ...
        ax,name,rep(k).lambda,n, ...
        rep(k).C,rep(k).R, ...
        e,core.measured.(ax),p);

    columnName=matlab.lang.makeValidName( ...
        strrep(name,'.','p'));

    T.(columnName)=p;
end

%% Conventional / random / all 398
baselineNames={ ...
    'Conventional_40','Random_40','All_398'};

baselineIDs={ ...
    idsConv,idsRandom,(1:Ns).'};

for k=1:3
    ids=baselineIDs{k};

    validate_ids( ...
        ids,numel(ids),Ns,baselineNames{k});

    [data,~]=analysis_prepare_data( ...
        cfg,ax,ids,core);

    cr=analysis_CR(data);
    e=data.D_pred-data.D_meas;

    metrics{numel(rep)+k}=metric_row( ...
        ax,baselineNames{k},NaN,numel(ids), ...
        cr.C,cr.R,e,data.D_meas,data.D_pred);

    T.(baselineNames{k})=data.D_pred;

    if k==3
        R.all398Weights=table( ...
            (1:Ns).',data.w, ...
            data.wAbsAll,data.nodeCountAll, ...
            'VariableNames',{'SensorID', ...
            'SignedWeight','AbsSdInRegion', ...
            'AssignedTENodes'});
    end

    names{end+1,1}=repmat( ...
        string(baselineNames{k}),numel(ids),1);
    idsCell{end+1,1}=ids;
end

R.summary=vertcat(metrics{:});
R.timeseries=T;

R.sensorIDs=table( ...
    vertcat(names{:}),vertcat(idsCell{:}), ...
    'VariableNames',{'Case','SensorID'});

R.xLabel=core.xLabel;
end

function row=metric_row(ax,name,lambda,n,C,R,e,meas,pred)
cc=NaN;

if std(meas)>0 && std(pred)>0
    rr=corrcoef(meas,pred);
    cc=rr(1,2);
end

row=table( ...
    string(ax),string(name),lambda,n,C,R, ...
    sqrt(mean(e.^2)),mean(abs(e)),mean(e),cc, ...
    'VariableNames',{'Axis','Case', ...
    'Lambda','SensorCount','C','R', ...
    'RMSE','MAE','Bias','Corr'});
end

function validate_ids(ids,n,Ns,label)
if numel(ids)~=n || ...
        numel(unique(ids))~=n || ...
        any(~isfinite(ids) | ids~=round(ids) | ...
        ids<1 | ids>Ns)
    error(['%s sensor IDs must be ' ...
        '%d unique integers 1:%d.'],label,n,Ns);
end
end
