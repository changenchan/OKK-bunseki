
function plot_selected_sensor_placements_3D()
% plot_selected_sensor_placements_3D.m
%
% 3-axis sensitivity distribution + selected 40 sensors
%
% One figure per lambda:
%   Left   : Sd,x + selected sensors
%   Center : Sd,y + selected sensors
%   Right  : Sd,z + selected sensors
%
% Output:
%   21 PNG files + 21 FIG files
%
% No additional MATLAB toolbox required.

clc;
close all;

%% =========================================================
% 1. Settings
% ==========================================================

Ns = 40;

rowStart = 1;
rowEnd   = 21;

% Sensitivity scatter settings (original values)
baseSize  = 6;
smallSize = baseSize / 3;
weakThr   = 0.015;

% Selected sensor marker
sensorMarkerSize = 30;

% Camera view (original values)
viewAz = -37.5;
viewEl = 30;

% Display options
showColorbar = true;
showGrid = true;
showAxisLabels = false;

% Save options
savePNG = true;
saveFIG = true;
pngResolution = 300;

axisList = {'x','y','z'};

%% =========================================================
% 2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));

if isempty(scriptDir)
    scriptDir = pwd;
end

projectDir = fileparts(scriptDir);

coreDataDir = fullfile(projectDir,'00_Core_Data');

modelFile = fullfile( ...
    coreDataDir,'ModelInfo.mat');

sensorFile = fullfile( ...
    coreDataDir,'sensor_coordinates.csv');

resultDir = fullfile( ...
    scriptDir,'Results','weighted_objective');

resultFile = fullfile( ...
    resultDir, ...
    'GA_40_wx0.333333333333_wy0.333333333333_wz0.333333333333.csv');

outputDir = fullfile( ...
    resultDir,'Placement_Figures_3D');

if ~exist(outputDir,'dir')
    mkdir(outputDir);
end

%% =========================================================
% 3. Input validation
% ==========================================================

if ~isfile(modelFile)
    error('ModelInfo.mat not found: %s',modelFile);
end

if ~isfile(sensorFile)
    error('sensor_coordinates.csv not found: %s',sensorFile);
end

if ~isfile(resultFile)
    error('GA result CSV not found: %s',resultFile);
end

%% =========================================================
% 4. Load ModelInfo
% ==========================================================

S = load(modelFile);

if ~isfield(S,'ModelInfo')
    error('ModelInfo was not found.');
end

ModelInfo = S.ModelInfo;

if ~isfield(ModelInfo,'XYZ_TE')
    error('ModelInfo.XYZ_TE was not found.');
end

XYZ = ModelInfo.XYZ_TE;

Nnode = size(XYZ,1);

fprintf('Number of nodes = %d\n',Nnode);

%% =========================================================
% 5. Load sensitivity distributions
% ==========================================================

Sd = struct();
Sz = struct();
colorLimits = struct();

for a = 1:3

    axisChar = axisList{a};

    Sd_rel = getSdRel(ModelInfo,axisChar);
    Sd_rel = Sd_rel(:);

    if numel(Sd_rel) ~= Nnode
        error('Sensitivity length mismatch: %s',axisChar);
    end

    Sd.(axisChar) = Sd_rel;

    markerSizes = baseSize*ones(Nnode,1);

    markerSizes(abs(Sd_rel)<=weakThr) = smallSize;

    Sz.(axisChar) = markerSizes;

    limits = [min(Sd_rel),max(Sd_rel)];

    if limits(1)==limits(2)
        delta = max(abs(limits(1)),1)*1e-6;
        limits = limits+[-delta delta];
    end

    colorLimits.(axisChar) = limits;

end

%% =========================================================
% 6. Load sensor coordinates
% ==========================================================

Tloc = readtable( ...
    sensorFile,'VariableNamingRule','preserve');

varNames = Tloc.Properties.VariableNames;

if all(ismember({'X','Y','Z'},varNames))

    XYZ_sensors_all = Tloc{:,{'X','Y','Z'}};

elseif all(ismember({'x','y','z'},varNames))

    XYZ_sensors_all = Tloc{:,{'x','y','z'}};

else

    error('Sensor coordinate columns X,Y,Z not found.');

end

if ismember('No in simulation',varNames)

    sensorIDs_all = round(Tloc{:,'No in simulation'});

elseif ismember('sensor_id',varNames)

    sensorIDs_all = round(Tloc{:,'sensor_id'});

elseif ismember('SensorID',varNames)

    sensorIDs_all = round(Tloc{:,'SensorID'});

else

    sensorIDs_all = (1:height(Tloc)).';

end

sensorIDs_all = sensorIDs_all(:);

if numel(unique(sensorIDs_all))~=numel(sensorIDs_all)
    error('Duplicate sensor IDs found.');
end

if any(~isfinite(XYZ_sensors_all(:)))
    error('Sensor coordinates contain NaN or Inf.');
end

%% =========================================================
% 7. Common spatial limits
% ==========================================================

xyzMin = min(XYZ,[],1);
xyzMax = max(XYZ,[],1);

xyzRange = xyzMax-xyzMin;

margin = 0.03*max(xyzRange);

commonXLim = [xyzMin(1)-margin,xyzMax(1)+margin];
commonYLim = [xyzMin(2)-margin,xyzMax(2)+margin];
commonZLim = [xyzMin(3)-margin,xyzMax(3)+margin];

%% =========================================================
% 8. Load GA results
% ==========================================================

GA = readtable( ...
    resultFile,'VariableNamingRule','preserve');

nRows = height(GA);

sensorColumns = arrayfun( ...
    @(k)sprintf('sensor%d',k), ...
    1:Ns,'UniformOutput',false);

requiredColumns = [{'lambda'},sensorColumns];

missingColumns = setdiff( ...
    requiredColumns,GA.Properties.VariableNames);

if ~isempty(missingColumns)

    error('Missing GA columns: %s', ...
        strjoin(missingColumns,', '));

end

currentRowEnd = min(rowEnd,nRows);

if rowStart>currentRowEnd
    error('No rows to display.');
end

selectedRows = rowStart:currentRowEnd;

nFigures = numel(selectedRows);

fprintf('Number of figures = %d\n',nFigures);

%% =========================================================
% 9. Create figures
% ==========================================================

for figIdx = 1:nFigures

    rowIdx = selectedRows(figIdx);

    lambda = GA.lambda(rowIdx);

    idsRaw = GA{rowIdx,sensorColumns};

    idsRaw = idsRaw(isfinite(idsRaw));

    ids = unique(round(idsRaw(:)),'stable');

    if numel(ids)~=Ns

        error( ...
            'Row %d: Expected %d sensors, found %d.', ...
            rowIdx,Ns,numel(ids));

    end

    [isFound,locations] = ismember( ...
        ids,sensorIDs_all);

    if any(~isFound)

        error( ...
            'Unknown sensor IDs in row %d: %s', ...
            rowIdx,mat2str(ids(~isFound).'));

    end

    XYZ_selected = XYZ_sensors_all(locations,:);

    fprintf( ...
        'Figure %d/%d: lambda = %.2f\n', ...
        figIdx,nFigures,lambda);

    %% -----------------------------------------------------
    % Create figure
    % ------------------------------------------------------

    fig = figure( ...
        'Color','w', ...
        'Name',sprintf('lambda = %.2f',lambda), ...
        'NumberTitle','off', ...
        'Units','pixels', ...
        'Position',[50 50 1800 650]);

    %% -----------------------------------------------------
    % Three sensitivity panels
    % ------------------------------------------------------

    for a = 1:3

        axisChar = axisList{a};

        Sd_rel = Sd.(axisChar);
        markerSizes = Sz.(axisChar);

        % Create axes directly with fixed positions
        % Leave sufficient top margin for lambda label

        leftMargin = 0.035;
        rightMargin = 0.025;
        gap = 0.025;

        panelWidth = ...
            (1-leftMargin-rightMargin-2*gap)/3;

        panelLeft = ...
            leftMargin+(a-1)*(panelWidth+gap);

        ax = axes( ...
            'Parent',fig, ...
            'Units','normalized', ...
            'Position',[panelLeft 0.12 panelWidth 0.72]);

        % Background sensitivity distribution
        scatter3( ...
            ax, ...
            XYZ(:,1), ...
            XYZ(:,2), ...
            XYZ(:,3), ...
            markerSizes, ...
            Sd_rel, ...
            'filled');

        hold(ax,'on');

        % Same 40 sensors in all three panels
        scatter3( ...
            ax, ...
            XYZ_selected(:,1), ...
            XYZ_selected(:,2), ...
            XYZ_selected(:,3), ...
            sensorMarkerSize, ...
            'k', ...
            'filled', ...
            'MarkerEdgeColor','w');

        % Original spatial proportions
        axis(ax,'equal');
        axis(ax,'vis3d');

        xlim(ax,commonXLim);
        ylim(ax,commonYLim);
        zlim(ax,commonZLim);

        % Original camera angle
        view(ax,viewAz,viewEl);

        if showGrid
            grid(ax,'on');
        else
            grid(ax,'off');
        end

        if showAxisLabels

            xlabel(ax,'X [m]');
            ylabel(ax,'Y [m]');
            zlabel(ax,'Z [m]');

        else

            xlabel(ax,'');
            ylabel(ax,'');
            zlabel(ax,'');

        end

        % Direction label outside the axes, above panel
        annotation( ...
            fig,'textbox', ...
            [panelLeft 0.86 panelWidth 0.045], ...
            'String',sprintf('S_{d,%s}',axisChar), ...
            'Interpreter','tex', ...
            'FontSize',17, ...
            'FontWeight','bold', ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'EdgeColor','none', ...
            'Color','k');

        % Colormap
        colormap(ax,'jet');
        clim(ax,colorLimits.(axisChar));

        if showColorbar

            cb = colorbar(ax);

            cb.FontSize = 10;

            cb.Label.String = ...
                sprintf('S_{d,%s}',axisChar);

            cb.Label.Interpreter = 'tex';

        end

        hold(ax,'off');

    end

    %% -----------------------------------------------------
    % Lambda label at top of entire figure
    % ------------------------------------------------------

    annotation( ...
        fig,'textbox', ...
        [0.40 0.93 0.20 0.05], ...
        'String',sprintf('\\lambda = %.2f',lambda), ...
        'Interpreter','tex', ...
        'FontSize',20, ...
        'FontWeight','bold', ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'EdgeColor','none', ...
        'Color','k');

    drawnow;

    %% -----------------------------------------------------
    % Save figure
    % ------------------------------------------------------

    fileBase = sprintf( ...
        'Placement_3D_lambda_%0.2f',lambda);

    if savePNG

        exportgraphics( ...
            fig, ...
            fullfile(outputDir,[fileBase '.png']), ...
            'Resolution',pngResolution);

    end

    if saveFIG

        savefig( ...
            fig, ...
            fullfile(outputDir,[fileBase '.fig']));

    end

end

%% =========================================================
% 10. Completion
% ==========================================================

fprintf('\n========================================\n');
fprintf('Completed successfully.\n');
fprintf('Total figures: %d\n',nFigures);
fprintf('Output directory:\n%s\n',outputDir);
fprintf('========================================\n');

end

%% =========================================================
% Helper function
% ==========================================================

function Sd_rel = getSdRel(ModelInfo,axis_label)

axis_label = lower(axis_label);

if isfield(ModelInfo,'Sd_rel_row') && ...
        isstruct(ModelInfo.Sd_rel_row) && ...
        isfield(ModelInfo.Sd_rel_row,axis_label)

    Sd_rel = ModelInfo.Sd_rel_row.(axis_label);

else

    error( ...
        'ModelInfo.Sd_rel_row.%s was not found.', ...
        axis_label);

end

end
