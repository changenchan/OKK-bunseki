
%% 01_check_GA_results_3D.m
%
% Check GA results for 3-axis sensor placement.
%
% Input:
%   ../05_Sensor_Placement_3D/Results/weighted_objective/
%
% Output:
%   Command Window only
%
% No CSV or figures are generated.

clear;
clc;

%% =========================================================
%  1. Settings
% ==========================================================

% Number of selected sensors
N_select = 40;

% Number of candidate sensors
N_candidate = 398;

% Expected lambda values
lambdaExpected = linspace(0,1,21)';

% Numerical tolerance
tol = 1e-8;

% Select CSV automatically or manually
useFileDialog = false;

% Filename of the GA result
csvName = ...
    'GA_40_wx0.333333333333_wy0.333333333333_wz0.333333333333.csv';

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

if useFileDialog

    [fileName,filePath] = uigetfile( ...
        fullfile(resultDir,'*.csv'), ...
        'Select GA result CSV');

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
%  3. Load CSV
% ==========================================================

T = readtable( ...
    csvFile,'VariableNamingRule','preserve');

fprintf('\n');
fprintf('============================================\n');
fprintf('  3D GA RESULT VALIDATION\n');
fprintf('============================================\n');
fprintf('File: %s\n',csvFile);
fprintf('Rows: %d\n',height(T));
fprintf('Columns: %d\n',width(T));

errorCount = 0;
warningCount = 0;

%% =========================================================
%  4. Check required columns
% ==========================================================

requiredColumns = { ...
    'lambda','wx','wy','wz', ...
    'Cx','Rx','Jx', ...
    'Cy','Ry','Jy', ...
    'Cz','Rz','Jz', ...
    'C3D','R3D','J3D'};

sensorColumns = cell(1,N_select);

for k = 1:N_select
    sensorColumns{k} = sprintf('sensor%d',k);
end

allColumns = [requiredColumns,sensorColumns];

missingColumns = setdiff( ...
    allColumns,T.Properties.VariableNames);

fprintf('\n[1] Column check\n');

if isempty(missingColumns)
    fprintf('PASS: All required columns exist.\n');
else
    fprintf('FAIL: Missing columns:\n');
    disp(missingColumns');
    errorCount = errorCount+1;
end

if ~isempty(missingColumns)
    error('Cannot continue because required columns are missing.');
end

%% =========================================================
%  5. Convert data to matrices
% ==========================================================

lambda = T.lambda;

wx = T.wx;
wy = T.wy;
wz = T.wz;

C = [T.Cx,T.Cy,T.Cz];
R = [T.Rx,T.Ry,T.Rz];
J = [T.Jx,T.Jy,T.Jz];

C3D = T.C3D;
R3D = T.R3D;
J3D = T.J3D;

sensors = T{:,sensorColumns};

N_rows = height(T);

allValues = T{:,allColumns};

%% =========================================================
%  6. Check missing / invalid values
% ==========================================================

fprintf('\n[2] Missing / invalid value check\n');

if ~isnumeric(allValues) || ...
        any(~isfinite(allValues(:)))

    fprintf('FAIL: NaN, Inf, or nonnumeric values found.\n');
    errorCount = errorCount+1;

else

    fprintf('PASS: All values are finite numeric values.\n');

end

%% =========================================================
%  7. Check lambda
% ==========================================================

fprintf('\n[3] Lambda check\n');

if N_rows == numel(lambdaExpected)

    if all(abs(lambda-lambdaExpected)<tol)

        fprintf('PASS: 21 lambda values from 0 to 1.\n');

    else

        fprintf('FAIL: Lambda values do not match.\n');
        errorCount = errorCount+1;

    end

else

    fprintf('FAIL: Expected 21 rows, found %d.\n',N_rows);
    errorCount = errorCount+1;

end

%% =========================================================
%  8. Check axis weights
% ==========================================================

fprintf('\n[4] Axis weight check\n');

W = [wx,wy,wz];

weightSum = sum(W,2);

validWeights = ...
    all(W(:)>=0) && ...
    all(W(:)<=1) && ...
    all(abs(weightSum-1)<tol);

constantWeights = ...
    all(all(abs(W-W(1,:))<tol));

if validWeights && constantWeights

    fprintf('PASS: Axis weights are valid.\n');

    fprintf('wx = %.12f\n',wx(1));
    fprintf('wy = %.12f\n',wy(1));
    fprintf('wz = %.12f\n',wz(1));

else

    fprintf('FAIL: Invalid or inconsistent weights.\n');
    errorCount = errorCount+1;

end

%% =========================================================
%  9. Check sensor IDs
% ==========================================================

fprintf('\n[5] Sensor ID check\n');

invalidRows = [];

for i = 1:N_rows

    ids = sensors(i,:);

    validRange = ...
        all(ids>=1) && ...
        all(ids<=N_candidate);

    validInteger = ...
        all(ids==round(ids));

    validUnique = ...
        numel(unique(ids))==N_select;

    if ~(validRange && validInteger && validUnique)
        invalidRows(end+1) = i; %#ok<SAGROW>
    end

end

if isempty(invalidRows)

    fprintf('PASS: All rows contain 40 unique sensors.\n');
    fprintf('PASS: All sensor IDs are integers in 1-398.\n');

else

    fprintf('FAIL: Invalid sensor rows:\n');
    disp(invalidRows);
    errorCount = errorCount+1;

end

%% =========================================================
% 10. Check C/R ranges
% ==========================================================

fprintf('\n[6] C/R range check\n');

CRall = [C,R,C3D,R3D];

if all(CRall(:)>=-tol) && all(CRall(:)<=1+tol)

    fprintf('PASS: All C/R values are within [0,1].\n');

else

    fprintf('WARNING: Some C/R values are outside [0,1].\n');

    warningCount = warningCount+1;

end

%% =========================================================
% 11. Recalculate axis objectives
% ==========================================================

fprintf('\n[7] Axis objective verification\n');

Jcalc = ...
    lambda.*C + (1-lambda).*R;

Jerror = abs(J-Jcalc);

maxJerror = max(Jerror(:));

fprintf('Maximum axis J error: %.12e\n',maxJerror);

if maxJerror<tol

    fprintf('PASS: Jx, Jy, Jz are correct.\n');

else

    fprintf('FAIL: Axis objective mismatch.\n');
    errorCount = errorCount+1;

end

%% =========================================================
% 12. Recalculate integrated C/R
% ==========================================================

fprintf('\n[8] Integrated C/R verification\n');

C3Dcalc = sum(W.*C,2);
R3Dcalc = sum(W.*R,2);

maxCerror = max(abs(C3D-C3Dcalc));
maxRerror = max(abs(R3D-R3Dcalc));

fprintf('Maximum C3D error: %.12e\n',maxCerror);
fprintf('Maximum R3D error: %.12e\n',maxRerror);

if maxCerror<tol && maxRerror<tol

    fprintf('PASS: C3D and R3D are correct.\n');

else

    fprintf('FAIL: Integrated C/R mismatch.\n');
    errorCount = errorCount+1;

end

%% =========================================================
% 13. Recalculate integrated objective
% ==========================================================

fprintf('\n[9] Integrated J verification\n');

J3Dcalc = sum(W.*J,2);

maxJ3Derror = max(abs(J3D-J3Dcalc));

fprintf('Maximum J3D error: %.12e\n',maxJ3Derror);

if maxJ3Derror<tol

    fprintf('PASS: J3D is correct.\n');

else

    fprintf('FAIL: J3D mismatch.\n');
    errorCount = errorCount+1;

end

%% =========================================================
% 14. Summary
% ==========================================================

fprintf('\n============================================\n');
fprintf('  VALIDATION SUMMARY\n');
fprintf('============================================\n');

fprintf('Total lambda conditions: %d\n',N_rows);
fprintf('Sensors per condition: %d\n',N_select);

fprintf('Errors: %d\n',errorCount);
fprintf('Warnings: %d\n',warningCount);

if errorCount==0 && warningCount==0

    fprintf('\nRESULT: ALL CHECKS PASSED\n');

elseif errorCount==0

    fprintf('\nRESULT: PASSED WITH WARNINGS\n');

else

    fprintf('\nRESULT: VALIDATION FAILED\n');

end

fprintf('============================================\n');
