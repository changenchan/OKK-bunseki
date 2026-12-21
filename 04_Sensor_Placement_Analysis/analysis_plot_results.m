
function analysis_plot_results(mode,cfg,p)
% Figures: representative 3 lambdas, overview and comparisons.

if ~cfg.output.saveFigures
    return;
end

vis=cfg.output.figureVisible;
folder=p.figureDir;

if ~exist(folder,'dir')
    mkdir(folder);
end

switch lower(mode)

    %% Representative placement figures
    case 'detail'
        d=p.data;
        e=p.error;
        c=p.contribution;
        y=p.dynamics;
        s=p.spatial;

        tag=sprintf('%s  lambda=%.2f', ...
            upper(d.axis),p.lambda);

        % 01: Estimation and residual
        f=newfig(vis,[100 100 1100 670]);

        subplot(2,1,1);
        plot(d.tPlot,d.D_meas,'k','LineWidth',1.5);
        hold on;
        plot(d.tPlot,d.D_pred,'b','LineWidth',1.3);

        if ~isempty(e.selectedRows)
            scatter( ...
                d.tPlot(e.selectedRows), ...
                d.D_pred(e.selectedRows), ...
                28,'r','filled');
        end

        grid on;
        xlabel(d.xLabel);
        ylabel('Displacement [source unit]');
        title(['Measured vs predicted: ' tag]);
        legend({'Measured','Predicted','Selected rows'}, ...
            'Location','best');

        subplot(2,1,2);
        plot(d.tPlot,e.residual,'r','LineWidth',1.2);
        hold on;
        plot(d.tPlot,e.rollingRMSE,'m--','LineWidth',1.2);
        yline(0,'k:');
        grid on;

        xlabel(d.xLabel);
        ylabel('Predicted - measured');
        title(sprintf('RMSE=%.4f; r=%.4f',e.RMSE,e.r));
        legend({'Residual','Rolling RMSE','Zero'}, ...
            'Location','best');

        save_fig(f,folder,'01_estimation.png');

        % 02: Positive/negative contributions
        f=newfig(vis,[100 100 1100 520]);

        plot(d.tPlot,c.positive,'r','LineWidth',1.1);
        hold on;
        plot(d.tPlot,c.negative,'b','LineWidth',1.1);
        plot(d.tPlot,c.net,'k','LineWidth',1.6);

        grid on;
        xlabel(d.xLabel);
        ylabel('Displacement contribution');

        legend({'Positive','Negative','Net'}, ...
            'Location','best');
        title(['Sensor contribution cancellation: ' tag]);

        save_fig(f,folder,'02_contribution_sums.png');

        % 03: Selected time contributions
        if ~isempty(e.selectedRows)
            [~,ix]=sort( ...
                mean(abs(d.contributions),1),'descend');

            ix=ix(1:min(cfg.contrib.topK,numel(ix)));

            f=newfig(vis,[100 100 1150 580]);

            bar(d.contributions(e.selectedRows,ix),'grouped');

            legend(cellstr(string(d.sensorIDs(ix))), ...
                'Location','eastoutside');

            set(gca, ...
                'XTick',1:numel(e.selectedRows), ...
                'XTickLabel',cellstr(string(e.selectedRows)));

            grid on;
            xlabel('Selected sample row');
            ylabel('Individual contribution');
            title(['Top sensor contributions: ' tag]);

            save_fig(f,folder,'03_selected_contributions.png');

            % Signed stacked contributions
            f=newfig(vis,[100 100 1150 580]);

            bar(d.contributions(e.selectedRows,ix),'stacked');

            legend(cellstr(string(d.sensorIDs(ix))), ...
                'Location','eastoutside');

            set(gca, ...
                'XTick',1:numel(e.selectedRows), ...
                'XTickLabel',cellstr(string(e.selectedRows)));

            grid on;
            xlabel('Selected sample row');
            ylabel('Signed contributions');
            title(['Stacked sensor contributions: ' tag]);

            save_fig( ...
                f,folder,'03b_selected_stacked_contributions.png');
        end

        % 04: Cross-correlation
        f=newfig(vis,[100 100 850 440]);

        plot( ...
            y.lagTable.LagSamples, ...
            y.lagTable.Correlation, ...
            'LineWidth',1.5);

        grid on;
        xlabel('Lag [samples]; positive = prediction delayed');
        ylabel('Normalized cross-correlation');

        title(sprintf( ...
            '%s: best lag %g samples, best r %.3f', ...
            tag,y.bestLagSamples,y.bestCorrelation));

        save_fig(f,folder,'04_lag_correlation.png');

        % 05: TE sensitivity and selected sensor positions
        f=newfig(vis,[100 100 1050 760]);

        nNode=size(d.XYZ_TE,1);
        sample=unique(round(linspace( ...
            1,nNode, ...
            min(cfg.spatial.maxBackgroundNodes,nNode))));

        scatter3( ...
            d.XYZ_TE(sample,1), ...
            d.XYZ_TE(sample,2), ...
            d.XYZ_TE(sample,3), ...
            8,d.Sd_rel(sample),'filled');

        hold on;

        coords=d.sensorXYZ(d.sensorIDs,:);
        absent=~all(isfinite(coords),2);

        % If sensor centroid is unavailable, use region centroid.
        coords(absent,:)=s.centroids(absent,:);
        good=all(isfinite(coords),2);

        scatter3( ...
            coords(good,1), ...
            coords(good,2), ...
            coords(good,3), ...
            55,'k','filled','MarkerEdgeColor','w');

        ix=find(good);

        for k=1:numel(ix)
            j=ix(k);

            text( ...
                coords(j,1),coords(j,2),coords(j,3), ...
                sprintf(' %d',d.sensorIDs(j)), ...
                'FontSize',7);
        end

        colorbar;
        axis equal;
        grid on;
        view(3);

        xlabel('X [model unit]');
        ylabel('Y [model unit]');
        zlabel('Z [model unit]');
        title(['Sd + selected sensors: ' tag]);

        save_fig(f,folder,'05_sensor_placement_3d.png');

        % 06: Region sensitivity cancellation
        [~,ix]=sort( ...
            s.regionTable.AbsWeight,'descend');

        ix=ix(1:min(cfg.spatial.topK,numel(ix)));

        f=newfig(vis,[100 100 1040 560]);

        subplot(1,2,1);

        barh([ ...
            s.regionTable.SignedWeight(ix), ...
            s.regionTable.AbsWeight(ix)]);

        set(gca, ...
            'YTick',1:numel(ix), ...
            'YTickLabel',cellstr(string(d.sensorIDs(ix))), ...
            'YDir','reverse');

        legend({'Signed','Absolute'},'Location','best');
        xlabel('Region Sd sum');
        ylabel('Sensor ID');
        grid on;

        subplot(1,2,2);

        barh(s.regionTable.WithinRegionCancelRatio(ix));

        set(gca, ...
            'YTick',1:numel(ix), ...
            'YTickLabel',cellstr(string(d.sensorIDs(ix))), ...
            'YDir','reverse');

        xlim([0,1.05]);
        xlabel('|sum(Sd)| / sum(|Sd|)');
        grid on;

        title(['Region sensitivity cancellation: ' tag]);

        save_fig(f,folder,'06_region_cancellation.png');

        % 07: TE regions of the most influential sensors
        nTop=min(cfg.spatial.topK,numel(ix));

        if nTop>0
            f=newfig(vis,[100 100 1160 700]);

            nCols=ceil(sqrt(nTop));
            nRows=ceil(nTop/nCols);

            for k=1:nTop
                j=ix(k);
                rows=find(d.assigned==d.sensorIDs(j));

                if isempty(rows)
                    continue;
                end

                nKeep=min( ...
                    cfg.spatial.maxNodesPerRegion,numel(rows));

                rows=rows(unique(round(linspace( ...
                    1,numel(rows),nKeep))));

                subplot(nRows,nCols,k);

                scatter3( ...
                    d.XYZ_TE(rows,1), ...
                    d.XYZ_TE(rows,2), ...
                    d.XYZ_TE(rows,3), ...
                    12,d.Sd_rel(rows),'filled');

                grid on;
                axis equal;
                view(3);

                title(sprintf('Sensor %d',d.sensorIDs(j)));
                xlabel('X');
                ylabel('Y');
                zlabel('Z');
            end

            save_fig(f,folder,'07_top_sensor_regions_3d.png');
        end

        % 08: Selected time windows
        if ~isempty(y.windowTable)
            nW=min(height(y.windowTable),4);

            f=newfig(vis,[100 100 1150 750]);

            for k=1:nW
                subset=y.windowSensorTable( ...
                    y.windowSensorTable.WindowID==k,:);

                [~,ord]=sort( ...
                    subset.TotalContributionVariation,'descend');

                subset=subset( ...
                    ord(1:min(cfg.dynamics.topK,numel(ord))),:);

                subplot(ceil(nW/2),2,k);

                bar(subset.DeltaContribution);

                set(gca, ...
                    'XTick',1:height(subset), ...
                    'XTickLabel',cellstr(string(subset.SensorID)));

                grid on;
                xlabel('Sensor ID');
                ylabel('Delta contribution');

                title(sprintf( ...
                    'Window %d: rows %d-%d', ...
                    k, ...
                    y.windowTable.StartRow(k), ...
                    y.windowTable.EndRow(k)));
            end

            save_fig(f,folder,'08_dynamics_windows.png');
        end

        % 09: Spatial snapshots at selected sample rows
        nSnap=min( ...
            cfg.spatial.maxTimePlots,numel(e.selectedRows));

        for snap=1:nSnap
            row=e.selectedRows(snap);
            f=newfig(vis,[100 100 1030 730]);

            scatter3( ...
                d.XYZ_TE(sample,1), ...
                d.XYZ_TE(sample,2), ...
                d.XYZ_TE(sample,3), ...
                7,d.Sd_rel(sample),'filled');

            hold on;

            selectedC=d.contributions(row,:).';

            scatter3( ...
                coords(good,1), ...
                coords(good,2), ...
                coords(good,3), ...
                65,selectedC(good), ...
                'filled','MarkerEdgeColor','k');

            [~,topOrder]=sort(abs(selectedC),'descend');

            for k=1:min( ...
                    cfg.spatial.topK,numel(topOrder))

                j=topOrder(k);

                if good(j)
                    text( ...
                        coords(j,1),coords(j,2),coords(j,3), ...
                        sprintf(' %d',d.sensorIDs(j)), ...
                        'FontWeight','bold');
                end
            end

            colorbar;
            axis equal;
            grid on;
            view(3);

            xlabel('X');
            ylabel('Y');
            zlabel('Z');

            title(sprintf( ...
                '%s: spatial snapshot at row %d',tag,row));

            save_fig(f,folder, ...
                sprintf('09_snapshot_row_%06d.png',row));
        end

        % 10: Opposite-motion intervals
        opp=y.oppositeTable;

        if ~isempty(opp)
            [~,oppOrder]=sort( ...
                abs(opp.ChangeDifference),'descend');

            for k=1:min( ...
                    cfg.dynamics.maxOppositePlots,numel(oppOrder))

                j=oppOrder(k);
                a=opp.StartRow(j);
                b=opp.EndRow(j);

                change=d.contributions(b,:) - ...
                    d.contributions(a,:);

                [~,ii]=sort(abs(change),'descend');

                ii=ii(1:min( ...
                    cfg.dynamics.topK,numel(ii)));

                f=newfig(vis,[100 100 1000 630]);

                subplot(2,1,1);

                plot( ...
                    d.tPlot(a:b),d.D_meas(a:b), ...
                    'k','LineWidth',1.4);

                hold on;

                plot( ...
                    d.tPlot(a:b),d.D_pred(a:b), ...
                    'b','LineWidth',1.4);

                grid on;
                xlabel(d.xLabel);
                ylabel('Displacement');

                title(sprintf( ...
                    '%s: opposite-slope interval %d',tag,j));

                legend({'Measured','Predicted'}, ...
                    'Location','best');

                subplot(2,1,2);
                bar(change(ii));

                set(gca, ...
                    'XTick',1:numel(ii), ...
                    'XTickLabel',cellstr(string(d.sensorIDs(ii))));

                xlabel('Sensor ID');
                ylabel('Contribution change');
                grid on;

                save_fig(f,folder, ...
                    sprintf('10_opposite_interval_%03d.png',j));
            end
        end

    %% Overview of all 21 lambda values
    case 'overview'
        T=p.summary;

        f=newfig(vis,[100 100 1080 780]);

        subplot(2,2,1);

        plot(T.Lambda,T.C,'o-','LineWidth',1.4);
        hold on;
        plot(T.Lambda,T.R,'s-','LineWidth',1.4);

        legend({'C','R'},'Location','best');
        xlabel('Lambda');
        grid on;

        subplot(2,2,2);
        plot(T.Lambda,T.RMSE,'o-','LineWidth',1.4);
        xlabel('Lambda');
        ylabel('RMSE');
        grid on;

        subplot(2,2,3);
        plot(T.Lambda,T.Corr,'o-','LineWidth',1.4);
        xlabel('Lambda');
        ylabel('Correlation');
        grid on;

        subplot(2,2,4);
        plot(T.C,T.R,'o-','LineWidth',1.4);
        xlabel('C');
        ylabel('R');
        grid on;

        for z=1:numel(cfg.lambda.detail)
            j=find( ...
                abs(T.Lambda-cfg.lambda.detail(z)) ...
                <cfg.lambda.tolerance,1);

            if ~isempty(j)
                hold on;
                plot( ...
                    T.C(j),T.R(j),'kp', ...
                    'MarkerSize',12, ...
                    'MarkerFaceColor','y');
            end
        end

        sgtitle(sprintf( ...
            '%s: all 21 GA lambda placements',upper(p.axis)));

        save_fig(f,folder,'lambda_overview.png');

        if isfield(p.sensitivity,'cumulative')
            f=newfig(vis,[100 100 750 470]);

            plot( ...
                p.sensitivity.cumulative.FractionNodes*100, ...
                p.sensitivity.cumulative.FractionAbsSensitivity*100, ...
                'LineWidth',1.7);

            xlabel('Top fraction of TE nodes [%]');
            ylabel('Cumulative share of |Sd| [%]');

            title(sprintf( ...
                '%s sensitivity concentration',upper(p.axis)));

            grid on;
            save_fig(f,folder,'sensitivity_cumulative.png');
        end

    %% Placement method comparison
    case 'comparison'
        T=p.comparison.timeseries;

        f=newfig(vis,[100 100 1200 680]);

        plot(T.PlotX,T.Measured,'k','LineWidth',2);
        hold on;

        labels={'Measured'};
        other=T.Properties.VariableNames;

        other=other(~ismember( ...
            other,{'SampleIndex','TimeSec','PlotX','Measured'}));

        for j=1:numel(other)
            plot( ...
                T.PlotX,T.(other{j}), ...
                'LineWidth',1.1);

            labels{end+1}=strrep(other{j},'_',' ');
        end

        grid on;
        xlabel(p.comparison.xLabel);
        ylabel('Displacement [source unit]');

        title(sprintf( ...
            '%s: GA 3 lambdas vs 3 baselines',upper(p.axis)));

        legend(labels,'Location','eastoutside');

        save_fig(f,folder,'comparison_displacement.png');

        f=newfig(vis,[100 100 1070 500]);

        bar(p.comparison.summary.RMSE);

        set(gca, ...
            'XTick',1:height(p.comparison.summary), ...
            'XTickLabel',cellstr(p.comparison.summary.Case));

        xtickangle(30);
        grid on;
        ylabel('RMSE');

        title(sprintf( ...
            '%s: estimation RMSE by placement',upper(p.axis)));

        save_fig(f,folder,'comparison_rmse.png');

    %% Experimental data figures
    case 'experimental'
        t=p.temperature.timeTable;

        f=newfig(vis,[100 100 950 540]);

        plot(t.PlotX,t.MeanDeltaT,'k','LineWidth',1.7);
        hold on;
        plot(t.PlotX,t.MaxDeltaT,'r','LineWidth',1.2);
        plot(t.PlotX,t.MinDeltaT,'b','LineWidth',1.2);

        grid on;
        xlabel(p.temperature.xLabel);
        ylabel('Delta temperature [source unit]');

        legend({'Mean','Maximum','Minimum'}, ...
            'Location','best');

        title('Measured temperature statistics');

        save_fig(f,folder,'temperature_overview.png');

        d=p.temperature.displacementTable;

        f=newfig(vis,[100 100 950 540]);

        plot(d.PlotX,d.MeasuredX,'r','LineWidth',1.2);
        hold on;
        plot(d.PlotX,d.MeasuredY,'g','LineWidth',1.2);
        plot(d.PlotX,d.MeasuredZ,'b','LineWidth',1.2);

        grid on;
        xlabel(p.temperature.xLabel);
        ylabel('Measured displacement [source unit]');

        legend({'X Higher','Y Higher','Z'}, ...
            'Location','best');

        title('Measured displacement changes from first sample');

        save_fig(f,folder,'measured_displacement_xyz.png');

    %% Cross-axis comparisons
    case 'cross_axis'
        T=p.summary;

        f=newfig(vis,[100 100 1000 540]);

        for ax={'x','y','z'}
            ix=string(T.Axis)==string(ax{1});

            if any(ix)
                plot( ...
                    T.Lambda(ix),T.RMSE(ix), ...
                    'o-','LineWidth',1.3);
                hold on;
            end
        end

        xlabel('Lambda');
        ylabel('RMSE [source unit]');
        grid on;

        title('RMSE across axes');
        legend({'X','Y','Z'},'Location','best');

        save_fig(f,folder,'all_axes_rmse.png');

        f=newfig(vis,[100 100 1000 540]);

        for ax={'x','y','z'}
            ix=string(T.Axis)==string(ax{1});

            if any(ix)
                plot( ...
                    T.C(ix),T.R(ix), ...
                    'o-','LineWidth',1.3);
                hold on;
            end
        end

        xlabel('C');
        ylabel('R');
        grid on;

        title('C-R tradeoff across X/Y/Z');
        legend({'X','Y','Z'},'Location','best');

        save_fig(f,folder,'all_axes_CR.png');

    otherwise
        error('Unknown plot mode: %s',mode);
end
end

function f=newfig(vis,position)
f=figure( ...
    'Color','w', ...
    'Visible',vis, ...
    'Position',position);
end

function save_fig(f,folder,name)
saveas(f,fullfile(folder,name));
close(f);
end
