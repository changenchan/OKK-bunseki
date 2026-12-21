clear all;
clc;

scriptDir = fileparts(mfilename('fullpath'));
inputDir = fullfile(scriptDir, '..', '00_FEM_Export');
outputDir = fullfile(scriptDir, '..', '00_Core_Data');

if ~exist(outputDir, 'dir')
    mkdir(outputDir);
end

stiff = mmread(fullfile(inputDir, 'stiff_coupled_mmf.txt'));
%mass = mmread(fullfile(inputDir, 'mass_coupled_mmf.txt'));
%damp = mmread(fullfile(inputDir, 'damp_coupled_mmf.txt'));

stiff = full(stiff);
%mass = full(mass);
%damp = full(damp);

% ノード情報のファイル読み込み（空白区切り）
mapping = readtable( ...
    fullfile(inputDir, 'stiff_coupled.mapping'), ...
    'FileType', 'text');
% 3列目が DO と F を兼ねているので分割
DOFstr = string(mapping.Var3);              % "UX", "UY", "UZ", "TEMP" など

% DO は先頭2文字
DO = categorical(extractBefore(DOFstr, 3));  % "UX","UY","UZ","TE"

% F は残り（3文字目以降）
F  = categorical(extractAfter(DOFstr, 2));   % "","" ,"" ,"MP"

% 他の列はそのまま
Node      = table2array(mapping(:,2));
MatrixEqn = table2array(mapping(:,1));

%取り出したデータを書き出す
save(fullfile(outputDir, 'DO.mat'), 'DO');
save(fullfile(outputDir, 'F.mat'), 'F');
save(fullfile(outputDir, 'Node.mat'), 'Node');
save(fullfile(outputDir, 'MatrixEqn.mat'), 'MatrixEqn');

index = [1:length(stiff)]';
Temp_index = find(DO=='TE');    % Temperature DOFs
Disp_index = setdiff(index,Temp_index); % Structure DOFs
New_index = [Disp_index; Temp_index];

New_stiff = stiff(New_index,New_index); % rearrange the original matrix
%New_mass = mass(New_index,New_index); % rearrange the original matrix
%New_damp = damp(New_index,New_index); % rearrange the original matrix

% Coupling stiffness:
Ku = New_stiff(1:length(Disp_index), 1:length(Disp_index));       % Top-left block [Ku]
Kc = New_stiff(1:length(Disp_index), length(Disp_index)+1:length(New_stiff));    % Top-right block [Kc]
Kt = New_stiff(length(Disp_index)+1:length(New_stiff), length(Disp_index)+1:length(New_stiff));  % Bottom-right block [Kt]

save(fullfile(outputDir, 'Ku.mat'), 'Ku', '-v7.3');
save(fullfile(outputDir, 'Kc.mat'), 'Kc', '-v7.3');
save(fullfile(outputDir, 'Kt.mat'), 'Kt', '-v7.3');

% Damping stiffness:
%C = New_damp(1:length(Disp_index), 1:length(Disp_index));
%Ct = New_damp(length(Disp_index)+1:length(New_damp), length(Disp_index)+1:length(New_damp));

% Mass stiffness:
%M = New_mass(1:length(Disp_index), 1:length(Disp_index));

% % PLotting
% figure()
% spy(mass)
% title('Original Mass Matrix')
% figure()
% spy(New_mass)
% title('Rearranged Mass Matrix')
% 
% figure()
% spy(damp)
% title('Original Damping Matrix')
% figure()
% spy(New_damp)
% title('Rearranged Damping Matrix')
% 
% figure()
% spy(stiff)
% title('Original Stiffness Matrix')
% figure()
% spy(New_stiff)
% title('Rearranged Stiffness Matrix')