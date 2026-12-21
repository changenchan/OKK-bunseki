
%% 02_plot_CR_vs_lambda_3D.m
%
% C-R scatter plots for 3-axis GA sensor placement
%
% X-axis : Completeness C
% Y-axis : Robustness R
% Color  : lambda (0 to 1)
%
% Figures:
%   1. Cx vs Rx
%   2. Cy vs Ry
%   3. Cz vs Rz
%   4. C3D vs R3D
%
% No GA optimization is performed.

clear;
clc;
close all;

%% =========================================================
%  1. User settings
% ==========================================================

% Number of sensors
N_select = 40;

% Axis weights used in GA
wx = 1/3;
wy = 1/3;
wz = 1/3;

% Select CSV manually
useFileDialog = false;

% Save figures
saveFigures = false;

% Figure settings
fontSize = 15;
markerSize = 55;
figurePosition = [150 150 720 550];

% Axis limits
xLimits = [0 1];
yLimits = [0 1];

% Colormap
nColors = 256;

%% =========================================================
%  2. Directory settings
% ==========================================================

scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);

resultDir = fullfile( ...
    projectDir, ...
    '05_Sensor_Placement_3D', ...
    'Results', ...
    'weighted_objective');

outputDir = fullfile( ...
    scriptDir, ...
    'Results', ...
    'CR_scatter');

if saveFigures && ~exist(outputDir,'dir')
    mkdir(outputDir);
end

%% =========================================================
%  3. Identify CSV
% ==========================================================

weightTag = sprintf( ...
    'wx%.12f_wy%.12f_wz%.12f',wx,wy,wz);

csvName = sprintf( ...
    'GA_%d_%s.csv',N_select,weightTag);

if useFileDialog

    [fileName,filePath] = uigetfile( ...
        fullfile(resultDir,'*.csv'), ...
        'Select 3D GA result CSV');

    if isequal(fileName,0)
        error('File selection canceled.');
    end

    csvFile = fullfile(filePath,fileName);

else

    csvFile = fullfile(resultDir,csvName);

end

if ~isfile(csvFile)
    error('CSV file not found: %s',csvFile);
end

%% =========================================================
%  4. Load CSV
% ==========================================================

T = readtable( ...
    csvFile,'VariableNamingRule','preserve');

requiredColumns = { ...
    'lambda','wx','wy','wz', ...
    'Cx','Rx','Cy','Ry','Cz','Rz', ...
    'C3D','R3D'};

missingColumns = setdiff( ...
    requiredColumns,T.Properties.VariableNames);

if ~isempty(missingColumns)
    error('Missing CSV columns: %s', ...
        strjoin(missingColumns,', '));
end

lambda = T.lambda(:);

Cx = T.Cx(:);
Rx = T.Rx(:);

Cy = T.Cy(:);
Ry = T.Ry(:);

Cz = T.Cz(:);
Rz = T.Rz(:);

C3D = T.C3D(:);
R3D = T.R3D(:);

% Sort by lambda
[lambda,idx] = sort(lambda);

Cx = Cx(idx);
Rx = Rx(idx);

Cy = Cy(idx);
Ry = Ry(idx);

Cz = Cz(idx);
Rz = Rz(idx);

C3D = C3D(idx);
R3D = R3D(idx);

% Read actual weights
wx = T.wx(1);
wy = T.wy(1);
wz = T.wz(1);

%% =========================================================
%  5. Prepare plotting data
% ==========================================================

Cdata = {Cx,Cy,Cz,C3D};
Rdata = {Rx,Ry,Rz,R3D};

axisLabels = {'x','y','z','3D'};

figureNames = { ...
    'C_x vs R_x', ...
    'C_y vs R_y', ...
    'C_z vs R_z', ...
    'C_{3D} vs R_{3D}'};

%% =========================================================
%  6. Plot C-R scatter figures
% ==========================================================

for a = 1:4

    fig = figure( ...
        'Color','w', ...
        'Position',figurePosition, ...
        'Name',figureNames{a});

    ax = axes(fig);

    hold(ax,'on');

    scatter( ...
        ax, ...
        Cdata{a}, ...
        Rdata{a}, ...
        markerSize, ...
        lambda, ...
        'filled', ...
        'Marker','o');

    % Colormap: blue -> cyan -> yellow -> red
    colormap(ax,jet(nColors));

    % Lambda color scale
    clim(ax,[0 1]);

    % Colorbar
    cb = colorbar(ax);

    cb.Label.String = '\lambda';
    cb.Label.FontSize = fontSize;

    cb.Ticks = [0 0.25 0.5 0.75 1];

    cb.FontSize = fontSize-1;

    % Axis labels
    if a <= 3

        xlabel(ax, ...
            sprintf('C_{%s}',axisLabels{a}), ...
            'FontSize',fontSize+2, ...
            'Interpreter','tex');

        ylabel(ax, ...
            sprintf('R_{%s}',axisLabels{a}), ...
            'FontSize',fontSize+2, ...
            'Interpreter','tex');

    else

        xlabel(ax,'C_{3D}', ...
            'FontSize',fontSize+2, ...
            'Interpreter','tex');

        ylabel(ax,'R_{3D}', ...
            'FontSize',fontSize+2, ...
            'Interpreter','tex');

    end

    % Axis limits
    xlim(ax,xLimits);
    ylim(ax,yLimits);

    xticks(ax,0:0.2:1);
    yticks(ax,0:0.2:1);

    % Square plot area
    axis(ax,'square');

    % Appearance
    grid(ax,'on');
    box(ax,'on');

    set(ax, ...
        'FontSize',fontSize, ...
        'LineWidth',1.0, ...
        'TickDir','out');

    hold(ax,'off');

    %% -----------------------------------------------------
    %  Optional figure export
    % ------------------------------------------------------

    if saveFigures

        outputName = sprintf( ...
            'CR_scatter_%s_%s.png', ...
            axisLabels{a},weightTag);

        exportgraphics( ...
            fig, ...
            fullfile(outputDir,outputName), ...
            'Resolution',300);

    end

end

%% =========================================================
%  7. Summary
% ==========================================================

fprintf('\n========================================\n');
fprintf('3D C-R scatter plotting completed.\n');
fprintf('========================================\n');

fprintf('Input: %s\n',csvFile);
fprintf('Lambda conditions: %d\n',numel(lambda));
fprintf('Sensors: %d\n',N_select);

fprintf('Axis weights:\n');
fprintf('  wx = %.12f\n',wx);
fprintf('  wy = %.12f\n',wy);
fprintf('  wz = %.12f\n',wz);

fprintf('\nGenerated figures:\n');
fprintf('  1. Cx vs Rx\n');
fprintf('  2. Cy vs Ry\n');
fprintf('  3. Cz vs Rz\n');
fprintf('  4. C3D vs R3D\n');

if saveFigures
    fprintf('\nFigures saved to:\n%s\n',outputDir);
else
    fprintf('\nFigures displayed only (not saved).\n');
end

fprintf('========================================\n');
