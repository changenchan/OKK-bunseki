
function R=analysis_spatial(data)
% Region-level sensitivity and spatial geometry.
% The original TE node assignments are preserved.

ids=data.sensorIDs;
n=numel(ids);

xyz=data.XYZ_TE;
sensorXYZ=data.sensorXYZ;

count=data.nodeCountAll(ids);
signed=data.s;
absSum=data.wAbsAll(ids);

positive=zeros(n,1);
negative=zeros(n,1);

meanSd=NaN(n,1);
medianSd=meanSd;
sdP95=meanSd;

centroid=NaN(n,3);
rmsRadius=NaN(n,1);
meanDistance=NaN(n,1);

for j=1:n
    ix=(data.assigned==ids(j));

    if ~any(ix)
        continue;
    end

    v=data.Sd_rel(ix);
    pts=xyz(ix,:);

    positive(j)=sum(v(v>0));
    negative(j)=sum(v(v<0));

    meanSd(j)=mean(v);
    medianSd(j)=median(v);

    av=sort(abs(v));
    sdP95(j)=av(max(1,ceil(0.95*numel(av))));

    centroid(j,:)=mean(pts,1);

    diffc=bsxfun( ...
        @minus,pts,centroid(j,:));

    rmsRadius(j)=sqrt(mean(sum(diffc.^2,2)));

    if all(isfinite(sensorXYZ(ids(j),:)))
        diffS=bsxfun( ...
            @minus,pts,sensorXYZ(ids(j),:));

        meanDistance(j)=mean( ...
            sqrt(sum(diffS.^2,2)));
    end
end

cancel=NaN(n,1);
ok=absSum>0;
cancel(ok)=abs(signed(ok))./absSum(ok);

R.regionTable=table( ...
    ids,count,signed,absSum, ...
    positive,negative,cancel, ...
    meanSd,medianSd,sdP95, ...
    centroid(:,1),centroid(:,2),centroid(:,3), ...
    rmsRadius, ...
    sensorXYZ(ids,1), ...
    sensorXYZ(ids,2), ...
    sensorXYZ(ids,3), ...
    meanDistance, ...
    'VariableNames',{'SensorID', ...
    'AssignedTENodes','SignedWeight', ...
    'AbsWeight','PositiveSd','NegativeSd', ...
    'WithinRegionCancelRatio', ...
    'MeanSd','MedianSd','P95AbsSd', ...
    'RegionCentroidX','RegionCentroidY', ...
    'RegionCentroidZ','RMSRegionRadius', ...
    'SensorX','SensorY','SensorZ', ...
    'MeanNodeToSensorDistance'});

R.meanRMSRadius=mean( ...
    rmsRadius(isfinite(rmsRadius)));

R.meanSensorDistance=NaN;

if any(isfinite(meanDistance))
    R.meanSensorDistance=mean( ...
        meanDistance(isfinite(meanDistance)));
end

R.centroids=centroid;
end
