function [data,core] = analysis_prepare_data(cfg,axisName,ids,core)
% Common input loading + exact nearest-selected-sensor assignment.
Ns = 398;
ids = double(ids(:));

if numel(ids)<1 || numel(unique(ids))~=numel(ids) || ...
        any(~isfinite(ids) | ids~=round(ids) | ids<1 | ids>Ns)
    error('Sensor IDs must be unique integers between 1 and 398.');
end

if nargin<4 || isempty(core)
    s = load(cfg.files.model,'ModelInfo');

    if ~isfield(s,'ModelInfo')
        error('ModelInfo missing from MAT file.');
    end

    m=s.ModelInfo;

    if ~isfield(m,'XYZ_TE') || ~isfield(m,'Sd_rel_row')
        error('ModelInfo.XYZ_TE or Sd_rel_row is missing.');
    end

    core.xyz=double(m.XYZ_TE);
    nNode=size(core.xyz,1);

    if size(core.xyz,2)~=3 || any(~isfinite(core.xyz(:)))
        error('XYZ_TE must be a finite Nnode x 3 matrix.');
    end

    for i=1:3
        ax='xyz';
        ax=ax(i);

        if ~isfield(m.Sd_rel_row,ax)
            error('ModelInfo.Sd_rel_row.%s missing.',ax);
        end

        tmpSd=m.Sd_rel_row.(ax);
        v=full(double(tmpSd(:)));

        if numel(v)~=nNode || any(~isfinite(v))
            error('Sd_rel_row.%s does not match XYZ_TE.',ax);
        end

        core.Sd.(ax)=v;
    end

    rank=readmatrix(cfg.files.rank);

    while ~isempty(rank) && all(isnan(rank(:,end)))
        rank(:,end)=[];
    end

    if ~isequal(size(rank),[nNode Ns]) || ...
            any(~isfinite(rank(:))) || ...
            any(rank(:)~=round(rank(:))) || ...
            any(rank(:)<1 | rank(:)>Ns)
        error('distance_rank must contain Nnode x 398 integer IDs.');
    end

    if any(any(sort(rank,2)~=repmat(1:Ns,nNode,1)))
        error('Each rank row must contain IDs 1:398 exactly once.');
    end

    core.rank=uint16(rank);
    clear rank m s;

    M=readtable(cfg.files.merged, ...
        'PreserveVariableNames',true);
    names=M.Properties.VariableNames;

    core.Ntime=height(M);
    core.Nnode=nNode;
    core.Nsensor=Ns;

    if core.Ntime<3
        error('At least 3 time rows are required.');
    end

    cols=arrayfun(@(k) sprintf('T%d',k),1:Ns, ...
        'UniformOutput',false);

    if ~all(ismember(cols,names))
        error('Merged CSV must include T1 to T398.');
    end

    % T399 and later: experimental temperature channels only.
    k=Ns+1;

    while ismember(sprintf('T%d',k),names)
        cols{end+1}=sprintf('T%d',k);
        k=k+1;
    end

    core.temperatureIDs=(1:numel(cols)).';
    core.temperature=double(M{:,cols});

    if any(~isfinite(core.temperature(:)))
        error('Temperature contains NaN or Inf.');
    end

    core.deltaTemperature = ...
        core.temperature-core.temperature(1,:);

    core.dT=core.deltaTemperature(:,1:Ns);

    for i=1:3
        ax='xyz';
        ax=ax(i);
        requested=cfg.measuredColumn.(ax);
        idx=find(strcmpi(names,requested),1);

        if isempty(idx)
            error('Measured column %s not found.',requested);
        end

        raw=double(M{:,idx});
        raw=raw(:);

        if any(~isfinite(raw))
            error('Measured %s has NaN/Inf.',ax);
        end

        core.measured.(ax)=raw-raw(1);
    end

    [core.tSec,core.hasRealTime,core.timeSource] = ...
        get_time(M,cfg);

    if core.hasRealTime
        core.tPlot=core.tSec/cfg.time.displayScale;
        core.xLabel=sprintf( ...
            'Time [10^{%g} s]',log10(cfg.time.displayScale));
    else
        core.tPlot=(1:core.Ntime).';
        core.xLabel='Sample index';
    end

    core.sensorXYZ=NaN(Ns,3);

    if ~isempty(cfg.files.sensorLocation) && ...
            isfile(cfg.files.sensorLocation)

        L=readtable(cfg.files.sensorLocation, ...
            'PreserveVariableNames',true);
        n=L.Properties.VariableNames;

        % ID の列：ttt_mm.csv は SensorID、旧 id_location は No in simulation
        idCol=find(strcmpi(strtrim(n),'SensorID') | ...
            strcmpi(strtrim(n),'No in simulation'),1);
        ix=find(strcmpi(n,'X'),1);
        iy=find(strcmpi(n,'Y'),1);
        iz=find(strcmpi(n,'Z'),1);

        if isempty(idCol) || isempty(ix) || ...
                isempty(iy) || isempty(iz)
            warning(['Sensor location CSV columns not found. ' ...
                'Spatial distances set NaN.']);
        else
            lID=double(L{:,idCol});
            coords=double(L{:, [ix iy iz]});

            valid=isfinite(lID) & ...
                lID==round(lID) & lID>=1 & lID<=Ns & ...
                all(isfinite(coords),2);

            for c=1:3
                core.sensorXYZ(:,c)=accumarray( ...
                    lID(valid),coords(valid,c), ...
                    [Ns,1],@mean,NaN);
            end
        end
    end

    fprintf(['Inputs: N_TE=%d, N_time=%d, ' ...
        'temp channels=%d; %s\n'], ...
        nNode,core.Ntime, ...
        numel(core.temperatureIDs),core.timeSource);
end

%% Individual placement
ax=lower(axisName);

if ~isfield(core.Sd,ax)
    error('Invalid prediction axis %s.',ax);
end

Sd=core.Sd.(ax);

if numel(ids)==Ns
    assigned=double(core.rank(:,1));
else
    hit=ismember(core.rank,uint16(ids));
    [ok,pos]=max(hit,[],2);

    if any(~ok)
        error('A TE node has no selected sensor.');
    end

    assigned=double(core.rank( ...
        sub2ind(size(core.rank), ...
        (1:core.Nnode).',pos)));
end

w=accumarray(assigned,Sd,[Ns,1],@sum,0);
wAbs=accumarray(assigned,abs(Sd),[Ns,1],@sum,0);
nodeCount=accumarray(assigned,1,[Ns,1],@sum,0);

s=w(ids);
C=bsxfun(@times,core.dT(:,ids),s.');

% Sum of all individual sensor contributions.
pred=sum(C,2);

if any(~isfinite(pred))
    error('Prediction has NaN/Inf.');
end

if max(abs(pred-core.dT*w)) > ...
        1e-8*max(1,max(abs(pred)))
    error('Contribution sum does not match displacement estimate.');
end

data=struct( ...
    'axis',ax, ...
    'sensorIDs',ids, ...
    'Ntime',core.Ntime, ...
    'Nnode',core.Nnode, ...
    'XYZ_TE',core.xyz, ...
    'sensorXYZ',core.sensorXYZ, ...
    'Sd_rel',Sd, ...
    'assigned',assigned, ...
    'w',w, ...
    'wAbsAll',wAbs, ...
    'nodeCountAll',nodeCount, ...
    's',s, ...
    'dT',core.dT(:,ids), ...
    'contributions',C, ...
    'D_meas',core.measured.(ax), ...
    'D_pred',pred, ...
    'tSec',core.tSec, ...
    'tPlot',core.tPlot, ...
    'xLabel',core.xLabel, ...
    'hasRealTime',core.hasRealTime);
end

function [tSec,realTime,source]=get_time(M,cfg)
names=M.Properties.VariableNames;
col=cfg.time.column;

if isempty(col)
    candidates={'Time','Time_s','Time [s]','Time(s)', ...
        'time_sec','time_seconds','ElapsedTime', ...
        'Elapsed_Time','Seconds','t_sec'};

    for j=1:numel(candidates)
        idx=find(strcmpi(names,candidates{j}),1);

        if ~isempty(idx)
            col=names{idx};
            break;
        end
    end
end

if ~isempty(col)
    idx=find(strcmpi(names,col),1);

    if isempty(idx)
        error('Time column %s not found.',col);
    end

    v=M{:,idx};

    if isdatetime(v)
        tSec=seconds(v(:)-v(1));
    elseif isduration(v)
        tSec=seconds(v(:));
    elseif isnumeric(v)
        tSec=double(v(:));
    else
        tSec=str2double(string(v(:)));
    end

    if cfg.time.zeroAtFirst
        tSec=tSec-tSec(1);
    end

    realTime=true;
    source=['CSV ' col ' [s]'];

elseif ~isempty(cfg.time.sampleIntervalSec)
    dt=cfg.time.sampleIntervalSec;

    if ~isscalar(dt) || ~isfinite(dt) || dt<=0
        error('Invalid sampling interval.');
    end

    tSec=(0:height(M)-1).'*dt;
    realTime=true;
    source=sprintf('Sampling interval %g s',dt);

else
    tSec=(0:height(M)-1).';
    realTime=false;
    source='sample index';
end

if any(~isfinite(tSec)) || any(diff(tSec)<=0)
    error('Time must be finite and strictly increasing.');
end
end