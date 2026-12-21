
%% 08_analyze_CR_vs_accuracy_3D.m
% Link GA completeness/robustness indices to the two RMSE references in 07.

clear; clc; close all;

scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir), scriptDir = pwd; end

projectRoot = fileparts(scriptDir);

result07 = fullfile( ...
    scriptDir,'Results','Estimation_Accuracy','Data');

outDir = fullfile( ...
    scriptDir,'Results','CR_vs_Accuracy');

if ~isfolder(outDir)
    mkdir(outDir);
end

%% 1. Read 07 results

f = fullfile(result07,'comparison_summary.csv');

assert(isfile(f), ...
    '07 comparison_summary.csv missing: %s',f);

A = readtable(f,'VariableNamingRule','preserve');

%% 2. Read GA results

GAfile = fullfile( ...
    projectRoot, ...
    '05_Sensor_Placement_3D', ...
    'Results','weighted_objective', ...
    'GA_40_wx0.333333333333_wy0.333333333333_wz0.333333333333.csv');

assert(isfile(GAfile), ...
    'GA CSV missing: %s',GAfile);

G = readtable(GAfile,'VariableNamingRule','preserve');

assert( ...
    numel(unique(A.lambda)) == height(A) && ...
    numel(unique(G.lambda)) == height(G), ...
    'Duplicate lambda values.');

[tf,loc] = ismembertol( ...
    A.lambda,G.lambda,1e-8,'DataScale',1);

assert(all(tf), ...
    'Some lambda values are missing from GA CSV.');

G = G(loc,:);

%% 3. Select C/R indices and RMSE metrics

metrics = { ...
    'Cx','Cy','Cz','C3D', ...
    'Rx','Ry','Rz','R3D'};

errors = { ...
    'RMSE_x','RMSE_y','RMSE_z','RMSE_3D', ...
    'RMSE398_x','RMSE398_y', ...
    'RMSE398_z','RMSE398_3D'};

assert(all(ismember( ...
    metrics,G.Properties.VariableNames)), ...
    'GA C/R columns missing.');

assert(all(ismember( ...
    errors,A.Properties.VariableNames)), ...
    '07 RMSE columns missing.');

T = table(A.lambda,'VariableNames',{'lambda'});

for i = 1:numel(metrics)
    T.(metrics{i}) = G.(metrics{i});
end

for i = 1:numel(errors)
    T.(errors{i}) = A.(errors{i});
end

if ismember( ...
    'Improvement_3D_pct',A.Properties.VariableNames)

    T.Improvement_3D_pct = A.Improvement_3D_pct;

end

writetable(T, ...
    fullfile(outDir,'CR_accuracy_merged.csv'));

%% 4. Pearson and Spearman correlations

n = numel(metrics)*numel(errors);

metricName = cell(n,1);
errorName = cell(n,1);

pearson = nan(n,1);
spearman = nan(n,1);

p = 0;

for i = 1:numel(metrics)

    for j = 1:numel(errors)

        p = p+1;

        x = double(T.(metrics{i}));
        y = double(T.(errors{j}));

        ok = isfinite(x) & isfinite(y);

        metricName{p} = metrics{i};
        errorName{p} = errors{j};

        if nnz(ok)>=3 && ...
                std(x(ok))>0 && std(y(ok))>0

            cc = corrcoef(x(ok),y(ok));
            pearson(p) = cc(1,2);

            rx = localTiedRank(x(ok));
            ry = localTiedRank(y(ok));

            cc = corrcoef(rx,ry);
            spearman(p) = cc(1,2);

        end

    end

end

CorrTable = table( ...
    string(metricName), ...
    string(errorName), ...
    pearson,spearman, ...
    'VariableNames',{ ...
        'CR_metric', ...
        'RMSE_metric', ...
        'Pearson_r', ...
        'Spearman_rho'});

writetable(CorrTable, ...
    fullfile(outDir,'CR_RMSE_correlations.csv'));

%% 5. Figure 1: Correlation heatmap

H = reshape( ...
    pearson,numel(errors),numel(metrics))';

fig = figure( ...
    'Color','w', ...
    'Position',[80 80 1100 700]);

imagesc(H,[-1 1]);

axis tight;
colormap(parula);
colorbar;

set(gca, ...
    'XTick',1:numel(errors), ...
    'XTickLabel',errors, ...
    'XTickLabelRotation',40, ...
    'YTick',1:numel(metrics), ...
    'YTickLabel',metrics, ...
    'FontSize',10);

title('Pearson correlation: C/R indices vs estimation RMSE');

for i = 1:size(H,1)

    for j = 1:size(H,2)

        if isfinite(H(i,j))

            text(j,i,sprintf('%.2f',H(i,j)), ...
                'HorizontalAlignment','center', ...
                'Color','k', ...
                'FontSize',9);

        end

    end

end

exportgraphics(fig, ...
    fullfile(outDir,'Figure_01_CR_RMSE_heatmap.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir,'Figure_01_CR_RMSE_heatmap.fig'));

%% 6. Figure 2: C3D/R3D vs RMSE

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1150 850]);

tiledlayout(2,2,'TileSpacing','compact');

indices = {'C3D','R3D'};
refs = {'RMSE_3D','RMSE398_3D'};

for i = 1:2

    for j = 1:2

        nexttile;

        scatter( ...
            T.(indices{i}), ...
            T.(refs{j}), ...
            75,T.lambda,'filled');

        xlabel(indices{i});
        ylabel([refs{j} ' [um]']);
        grid on;

        idx = find( ...
            strcmp(metricName,indices{i}) & ...
            strcmp(errorName,refs{j}),1);

        title(sprintf( ...
            'Pearson r = %.3f',pearson(idx)));

        for k = 1:height(T)

            text( ...
                T.(indices{i})(k), ...
                T.(refs{j})(k), ...
                sprintf(' %.2f',T.lambda(k)), ...
                'FontSize',8);

        end

    end

end

cb = colorbar;
cb.Label.String = 'lambda';

exportgraphics(fig, ...
    fullfile(outDir,'Figure_02_C3D_R3D_scatter.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir,'Figure_02_C3D_R3D_scatter.fig'));

%% 7. Figure 3: Lambda dependence

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 1050 700]);

tiledlayout(2,1,'TileSpacing','compact');

nexttile;

plot( ...
    T.lambda,T.C3D,'-o', ...
    T.lambda,T.R3D,'-s', ...
    'LineWidth',1.5);

ylabel('C3D / R3D');
legend('C3D','R3D','Location','best');
grid on;

nexttile;

plot( ...
    T.lambda,T.RMSE_3D,'-o', ...
    T.lambda,T.RMSE398_3D,'-s', ...
    'LineWidth',1.5);

xlabel('lambda');
ylabel('3D RMSE [um]');

legend( ...
    'GA40 vs measured', ...
    'GA40 vs all398', ...
    'Location','best');

grid on;

exportgraphics(fig, ...
    fullfile(outDir,'Figure_03_lambda_indices_RMSE.png'), ...
    'Resolution',250);

savefig(fig, ...
    fullfile(outDir,'Figure_03_lambda_indices_RMSE.fig'));

%% 8. Save results

[~,im] = min(T.RMSE_3D);
[~,ia] = min(T.RMSE398_3D);

fid = fopen( ...
    fullfile(outDir,'analysis_notes.txt'),'w');

fprintf(fid,'08: C/R versus estimation accuracy\n');

fprintf(fid, ...
    'Best measured-reference lambda = %.2f, RMSE3D = %.5f um\n', ...
    T.lambda(im),T.RMSE_3D(im));

fprintf(fid, ...
    'Best all398-reference lambda = %.2f, RMSE3D = %.5f um\n', ...
    T.lambda(ia),T.RMSE398_3D(ia));

fprintf(fid, ...
    'Pearson/Spearman are associations, not causal proof.\n');

fprintf(fid, ...
    'R is a noise-robustness index; assess it using 09 as well.\n');

fclose(fid);

save( ...
    fullfile(outDir,'analysis_results.mat'), ...
    'T','CorrTable','H','-v7.3');

fprintf('08 complete. Output: %s\n',outDir);

%% Local function

function r = localTiedRank(x)

    x = x(:);

    [s,idx] = sort(x);

    r = zeros(size(x));

    n = numel(x);
    k = 1;

    while k<=n

        q = k;

        while q<n && s(q+1)==s(k)
            q = q+1;
        end

        r(idx(k:q)) = (k+q)/2;
        k = q+1;

    end

end
