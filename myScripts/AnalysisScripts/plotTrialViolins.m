function [violinFig, contributorCounts, plotDetails] = plotTrialViolins(n1Data,p2Data,corrData,seriesLabels,measurement,figureTitle)
%PLOTTRIALVIOLINS MATLAB rendering of statsfigs.R trial-plot conventions.
% Rows: conditions; columns: presentation positions. Mean crossbars, Gaussian
% bw.nrd0 KDE, trimmed tails, area scaling, and jittered condition-colour dots.
% Like R's ylim(), limits filter the PLOTTED values before KDE/mean calculation.
% Friedman tests must use the original unfiltered arrays, not these plot copies.
if nargin < 5, measurement = 'maximum'; end
if nargin < 6, figureTitle = 'Trial-by-trial envelope analysis'; end
assert(isequal(size(n1Data),size(p2Data),size(corrData)), ...
    'N1, P2 and correlation arrays must have matching dimensions.');
assert(size(n1Data,1) == numel(seriesLabels),'Provide one label per measurement row.');
assert(ismember(measurement,{'maximum','mean'}),'Measurement must be maximum or mean.');
allData = {n1Data,p2Data,corrData};
panelTitles = {'N1 magnitude','P2 magnitude','Prediction correlation'};
yLabels = {['Normalised N1 GFP ',measurement], ...
    ['Normalised P2 GFP ',measurement],'95th-percentile-scaled prediction correlation'};
limits = [-2.5,3.5; -2.5,3.5; -0.2,0.5];
panelColours = [248,118,109;97,156,255;0,186,56]/255;
nSeries = size(n1Data,1);
hasAnyData = false(nSeries,1);
lastTrial = 0;
for panel = 1:3
    hasAnyData = hasAnyData | any(isfinite(allData{panel}),2);
    cols = find(any(isfinite(allData{panel}),1));
    if ~isempty(cols), lastTrial = max(lastTrial,cols(end)); end
end
contributorCounts = zeros(3,lastTrial);
plotDetails = struct('bandwidth',nan(3,lastTrial),'means',nan(3,lastTrial), ...
    'plottedCounts',zeros(3,lastTrial),'excludedByLimits',zeros(3,lastTrial), ...
    'limits',limits);
if lastTrial == 0
    warning('plotTrialViolins:NoData','No finite measurements available.');
    violinFig = gobjects(0);
    return
end
% Preserve colours across full/common figures, including extra user conditions.
colours = lines(nSeries);
if nSeries > 7, colours = turbo(nSeries); end
% Local stream gives reproducible jitter without changing the fitting RNG.
jitterStream = RandStream('mt19937ar','Seed',0);
violinFig = figure('Name',figureTitle, ...
    'Units','normalized','Position',[0.05,0.08,0.90,0.80]);
violinLayout = tiledlayout(violinFig,3,1,'TileSpacing','compact','Padding','compact');
title(violinLayout,{figureTitle,'Dots = conditions; bars = means; n = available measurements'});
for panel = 1:3
    ax = nexttile(violinLayout);
    hold(ax,'on');
    data = allData{panel}(:,1:lastTrial);
    visibleData = data;
    outside = isfinite(data) & (data < limits(panel,1) | data > limits(panel,2));
    visibleData(outside) = NaN;
    plotDetails.excludedByLimits(panel,:) = sum(outside,1);
    if any(outside(:))
        warning('plotTrialViolins:ScaleLimits', ...
            '%s: %d values excluded from plotted summaries by R-script axis limits; tests retain them.', ...
            panelTitles{panel},sum(outside(:)));
    end
    densityY = cell(1,lastTrial);
    density = cell(1,lastTrial);
    maxDensity = 0;
    for trial = 1:lastTrial
        contributorCounts(panel,trial) = sum(isfinite(data(:,trial)));
        values = visibleData(isfinite(visibleData(:,trial)),trial);
        plotDetails.plottedCounts(panel,trial) = numel(values);
        if isempty(values), continue; end
        plotDetails.means(panel,trial) = mean(values);
        [densityY{trial},density{trial},plotDetails.bandwidth(panel,trial)] = ...
            trialViolinDensity(values);
        if ~isempty(density{trial})
            maxDensity = max(maxDensity,max(density{trial}));
        end
    end
    % ggplot's default scale='area': one density-to-width scale per panel,
    % rather than independently making every violin equally wide.
    for trial = 1:lastTrial
        if ~isempty(density{trial}) && maxDensity > 0
            halfWidth = 0.5*density{trial}/maxDensity;
            fill(ax,[trial-halfWidth;flipud(trial+halfWidth)], ...
                [densityY{trial};flipud(densityY{trial})],panelColours(panel,:), ...
                'FaceAlpha',0.4,'EdgeColor',panelColours(panel,:), ...
                'LineWidth',0.85,'HandleVisibility','off');
        end
    end
    % geom_jitter(height=NULL) defaults to 40% of the y-data resolution.
    uniqueValues = unique(visibleData(isfinite(visibleData)));
    resolution = 1;
    if numel(uniqueValues) > 1, resolution = min(diff(uniqueValues)); end
    jitterHeight = 0.4*resolution;
    for trial = 1:lastTrial
        valid = isfinite(visibleData(:,trial));
        values = visibleData(valid,trial);
        n = numel(values);
        if n == 0, continue; end
        centre = plotDetails.means(panel,trial);
        plot(ax,trial+[-0.425,0.425],[centre,centre],'-', ...
            'Color',panelColours(panel,:),'LineWidth',1.5,'HandleVisibility','off');
        jitterX = 0.2*(2*rand(jitterStream,n,1)-1);
        jitterY = jitterHeight*(2*rand(jitterStream,n,1)-1);
        scatter(ax,trial+jitterX,values+jitterY,18,colours(valid,:), ...
            'filled','HandleVisibility','off');
    end
    xlim(ax,[0.5,lastTrial+0.5]);
    ylim(ax,limits(panel,:));
    xticks(ax,1:lastTrial);
    tickLabels = arrayfun(@(j) sprintf('%d (n=%d)',j,contributorCounts(panel,j)), ...
        1:lastTrial,'UniformOutput',false);
    xticklabels(ax,tickLabels);
    xtickangle(ax,45);
    xlabel(ax,'Trial presentation position');
    ylabel(ax,yLabels{panel});
    title(ax,panelTitles{panel});
    box(ax,'on');
    grid(ax,'off');
    if panel == 1
        rows = find(hasAnyData);
        legendHandles = gobjects(numel(rows),1);
        for k = 1:numel(rows)
            legendHandles(k) = plot(ax,NaN,NaN,'o', ...
                'MarkerFaceColor',colours(rows(k),:), ...
                'MarkerEdgeColor',colours(rows(k),:),'LineStyle','none');
        end
        lgd = legend(ax,legendHandles,seriesLabels(hasAnyData), ...
            'Interpreter','none','FontSize',8);
        lgd.Layout.Tile = 'east';
    end
end
end
