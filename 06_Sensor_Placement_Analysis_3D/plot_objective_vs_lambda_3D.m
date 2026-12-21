
%% 03_plot_objective_vs_lambda_3D.m
%
% Analyze objective values for 3-axis GA sensor placement.
%
% Figure 1:
%   Jx, Jy, Jz and J3D versus lambda
%
% Figure 2:
%   Grouped bar chart of Jx, Jy and Jz
%
% Input:
%   ../05_Sensor_Placement_3D/Results/weighted_objective/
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

% Plot appearance
fontSize = 14;
lineWidth = 2.0;
markerSize = 5;

% Figure size
figurePosition = [150 150 850 550];

% Axis limits
xLimits = [0 1];
yLimits = [0 1];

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
    'objective_vs_lambda');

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
    'Jx','Jy','Jz','J3D'};

missingColumns = setdiff( ...
    requiredColumns,T.Properties.VariableNames);

if ~isempty(missingColumns)
    error('Missing CSV columns: %s', ...
        strjoin(missingColumns,', '));
end

% Sort by lambda
[lambda,idx] = sort(T.lambda(:));

Jx = T.Jx(idx);
Jy = T.Jy(idx);
Jz = T.Jz(idx);
J3D = T.J3D(idx);

% Actual axis weights
wx = T.wx(1);
wy = T.wy(1);
wz = T.wz(1);

%% =========================================================
%  5. Recalculate integrated objective
% ==========================================================

J3Dcalc = wx*Jx + wy*Jy + wz*Jz;

maxError = max(abs(J3D-J3Dcalc));

if maxError > 1e-8
    error('J3D values are inconsistent with axis weights.');
end

fprintf('\nJ3D consistency check: PASS\n');
fprintf('Maximum error: %.12e\n',maxError);

%% =========================================================
%  6. Plot settings
% ==========================================================

% Consistent colors
colorX = [0.0000 0.4470 0.7410];
colorY = [0.8500 0.3250 0.0980];
colorZ = [0.4660 0.6740 0.1880];
color3D = [0.2500 0.2500 0.2500];

%% =========================================================
%  7. Figure 1: J versus lambda
% ==========================================================

fig1 = figure( ...
    'Color','w', ...
    'Position',figurePosition, ...
    'Name','Objective values vs lambda');

hold on;

plot(lambda,Jx,'-o', ...
    'Color',colorX, ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'MarkerFaceColor',colorX);

plot(lambda,Jy,'-s', ...
    'Color',colorY, ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'MarkerFaceColor',colorY);

plot(lambda,Jz,'-^', ...
    'Color',colorZ, ...
    'LineWidth',lineWidth, ...
    'MarkerSize',markerSize, ...
    'MarkerFaceColor',colorZ);

plot(lambda,J3D,'-d', ...
    'Color',color3D, ...
    'LineWidth',lineWidth+0.5, ...
    'MarkerSize',markerSize+1, ...
    'MarkerFaceColor',color3D);

xlabel('\lambda','FontSize',fontSize+2);
ylabel('Objective value J','FontSize',fontSize+2);

legend( ...
    {'J_x','J_y','J_z','J_{3D}'}, ...
    'Location','best', ...
    'FontSize',fontSize);

xlim(xLimits);
ylim(yLimits);

xticks(0:0.1:1);
yticks(0:0.1:1);

grid on;
box on;

set(gca, ...
    'FontSize',fontSize, ...
    'LineWidth',1.0, ...
    'TickDir','out');

hold off;

%% =========================================================
%  8. Figure 2: Grouped bar chart
% ==========================================================

fig2 = figure( ...
    'Color','w', ...
    'Position',[150 150 1050 550], ...
    'Name','Axis objective comparison');

Jmatrix = [Jx,Jy,Jz];

b = bar(lambda,Jmatrix,'grouped');

b(1).FaceColor = colorX;
b(2).FaceColor = colorY;
b(3).FaceColor = colorZ;

xlabel('\lambda','FontSize',fontSize+2);
ylabel('Objective value J','FontSize',fontSize+2);

legend( ...
    {'J_x','J_y','J_z'}, ...
    'Location','best', ...
    'FontSize',fontSize);

xlim([-0.03 1.03]);
ylim(yLimits);

xticks(0:0.1:1);
yticks(0:0.1:1);

grid on;
box on;

set(gca, ...
    'FontSize',fontSize, ...
    'LineWidth',1.0, ...
    'TickDir','out');

%% =========================================================
%  9. Optional figure export
% ==========================================================

if saveFigures

    outputName1 = sprintf( ...
        'J_vs_lambda_%s.png',weightTag);

    outputName2 = sprintf( ...
        'J_axis_comparison_%s.png',weightTag);

    exportgraphics( ...
        fig1, ...
        fullfile(outputDir,outputName1), ...
        'Resolution',300);

    exportgraphics( ...
        fig2, ...
        fullfile(outputDir,outputName2), ...
        'Resolution',300);

end

%% =========================================================
% 10. Summary
% ==========================================================

fprintf('\n========================================\n');
fprintf('Objective analysis completed.\n');
fprintf('========================================\n');

fprintf('Input CSV: %s\n',csvFile);
fprintf('Lambda conditions: %d\n',numel(lambda));
fprintf('Sensors: %d\n',N_select);

fprintf('\nAxis weights:\n');
fprintf('  wx = %.12f\n',wx);
fprintf('  wy = %.12f\n',wy);
fprintf('  wz = %.12f\n',wz);

fprintf('\nGenerated figures:\n');
fprintf('  1. Jx, Jy, Jz, J3D vs lambda\n');
fprintf('  2. Grouped comparison of Jx, Jy, Jz\n');

if saveFigures
    fprintf('\nFigures saved to:\n%s\n',outputDir);
else
    fprintf('\nFigures displayed only (not saved).\n');
end

fprintf('========================================\n');
