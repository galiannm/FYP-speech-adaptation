addpath ../libs/cnsp_utils
addpath ../libs/cnsp_utils/cnd
addpath ../libs/mTRF-Toolbox_v2/mtrf
addpath ../libs/NoiseTools
addpath ../libs/eeglab
eeglab

feature = 'wordOnset'; % 'wordOnset' or 'envelope'
analysisType = 'trials'; % 'chunks' or 'trials'

superSub = true;
chunkLength = 1;

scriptFolder = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptFolder));

if strcmp(feature,'envelope')
    if strcmp(analysisType,'chunks')
        S = load(fullfile(projectRoot,'chuncksAnalysis', ...
            'resultsChunks','timeAnalysis_summary.mat'));

        commonMeasurements = {S.p2Val, S.n1Val, S.pcorr_nonnorm};
        chunkLength = S.defaultChunkLength;
    else
        S = load(fullfile(scriptFolder, 'envelope_trial_measurements.mat'));
        commonMeasurements = {S.p2ValMax, S.n1ValMax, S.pcorr_nonnorm};
    end
    featureName = {'P2', 'N1', 'Pred Corr'};
elseif strcmp(feature, 'wordOnset')
    if superSub 
        resultsDir = fullfile(scriptFolder,'resultsChunks', ...
            'superSubject','wordOnset','combinedConditions');
    else 
        resultsDir = fullfile(scriptFolder,'resultsChunks','wordOnset');
    end
    S = load(fullfile(resultsDir,'wordOnset_timeAnalysis_summary.mat'));

    commonMeasurements = {S.n400Val, S.n400Peak, S.pcorr_nonnorm};
    featureName = {'N400 mean','N400 minimum','Pred Corr'};
    chunkLength = S.defaultChunkLength;
else    
    error('Unknown feature: %s', feature);
end

dataLen = S.dataLen;
dataMainFoldersLabels = S.dataMainFoldersLabels;

%% ============ PREPARE DATA ============

% Select conditions with available measurements
included = dataLen > 0;
datasetLabels = dataMainFoldersLabels(included);

% Find number of common chunks
nCommon = min(dataLen(included));

commonFeatures = cell(1,3);

for i = 1:3
    commonFeatures{i} = commonMeasurements{i}(included,1:nCommon);

    assert(all(isfinite(commonFeatures{i}(:))), ...
        'Missing measurements for %s.',featureName{i});
end


%% ============ FRIEDMAN TEST ============

pFriedman = nan(1,3);

for i = 1:3
    pFriedman(i) = friedman(commonFeatures{i},1,'off');

    fprintf('Friedman p-value for %s: %.6f\n', featureName{i},pFriedman(i));
end

%% ============ PAIRED WILCOXON TESTS ============

function results = pairedWilCoxonTest(commonFeature, featureName)
    nCommon = size(commonFeature,2);

    values = nan(1,nCommon-1);

    for c = 2:nCommon
        values(c-1) = signrank(commonFeature(:,1), commonFeature(:,c));
    end

    % Benjamini-Hochberg correction
    [pSorted, idx] = sort(values);

    m = numel(values);

    pAdjusted = pSorted .* m ./ (1:m);

    for i = m-1:-1:1
        pAdjusted(i) = min(pAdjusted(i), pAdjusted(i+1));
    end

    pAdjusted = min(pAdjusted,1);
    pAdjusted(idx) = pAdjusted;

    % Display results
    results = table((2:nCommon)', ...
                    values', ...
                    pAdjusted', ...
                    'VariableNames', ...
                    {'Chunk',featureName,'AdjustedPValue'});

    disp(results);

end

for i = 1:3
    if pFriedman(i) < 0.05
        pairedWilCoxonTest(commonFeatures{i},featureName{i});
    end
end

%% ============ VIOLIN PLOT ============

function [] = violinPlot(commonFeature, featureName, nCommon, datasetLabels)
    figure;
    hold on;

    violinplot(commonFeature);
    colours = lines(size(commonFeature,1));

    for c = 1:nCommon

        values = commonFeature(:,c);

        for dot = 1:numel(values)
            datasetDots(dot) = scatter(c, values(dot), 30, colours(dot,:), 'filled');
        end 
        m = mean(values);

        meanLine = plot([c-0.4,c+0.4],[m,m],'k','LineWidth',2);
        legend([datasetDots(:); meanLine], ...
            [string(datasetLabels(:)); "Mean across datasets/conditions"], ...
            'Interpreter','none','Location','bestoutside');
    end

    xlabel('Chunk');
    ylabel(sprintf('Normalised %s magnitude', featureName));
    title(sprintf('%s magnitude across common chunks', featureName));

    hold off;
end

for i = 1:3
    violinPlot(commonFeatures{i}, featureName{i}, nCommon, datasetLabels);
end

%% ============ MEAN AND STANDARD ERROR ============

meanFeatures = nan(3,nCommon);
semFeatures = nan(3,nCommon);

for i = 1:3
    values = commonFeatures{i};

    meanFeatures(i,:) = mean(values,1);
    semFeatures(i,:) = std(values,0,1) / sqrt(size(values,1));
end


%% ============ LINE PLOT ============

function [] = linePlot(meanValues, sem, featureName, analysisType, chunkLength)
    nCommon = numel(meanValues);
    figure;

    if strcmp(analysisType, 'chunks')
        x = ((1: nCommon) - 0.5) * chunkLength;
        xLabel = 'Time (s)';
    else
        x = 1:nCommon;
        xLabel = 'Trial presentation position';
    end

    errorbar(x, meanValues, sem,'-o');

    xlabel('Position');
    ylabel(sprintf('Normalised %s',featureName));
    title(sprintf('%s across common positions',featureName));

    grid on;
end

for i = 1:3
    linePlot(meanFeatures(i,:),semFeatures(i,:), ...
        featureName{i},analysisType,chunkLength);
end