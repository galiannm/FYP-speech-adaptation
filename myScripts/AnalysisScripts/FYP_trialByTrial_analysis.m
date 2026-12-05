%% Initialise

scriptFolder = fileparts(mfilename('fullpath'));
projectRoot = fileparts(fileparts(scriptFolder));
addpath(fullfile(projectRoot,'libs','cnsp_utils'));

feature = 'envelope';
nTrials = 25; % Maximum number of trial positions to analyse
plotNormFlag = 0; % Average model weights without rescaling each model
resultsDir = fullfile(scriptFolder,sprintf('resultsTrials_%s',feature));
assert(isfolder(resultsDir),'Results folder not found: %s',resultsDir);

%% Select datasets

dataMainFolders = {'AAD_KULeuven/', 'AliceSpeech/', 'diliBach/', 'FDSpeech_L1/', ...
    'LalorNatSpeech/', 'LalorNatSpeechReverse/', 'SparrKULee1', 'childStoriesEEG_Sysoeva/', 'cocktailAttSwitch/', ...
    'cocktailAttSwitch/', 'fNIRS_podcast/', 'musicImagery/', 'polyphonicBach/', 'spectrotemporalModulationsIgnacio/', ...
    'hyperscanningAmir_Listening/', 'podcastListeningEEG/', 'ComedyShowEEG/', 'speechEmotionAdultEEG/', 'speechTrustEEG/', ...
    'sungSpeechCantisani_melody', 'sungSpeechCantisani_song'};
    
stimFeatureDataset = [1, 1, 1, 1, ...
                        1, 1, 1, 1, 1, ...
                        2, 1, 1, 3, 1, ...
                        1, 1, 1, 1, 1, ...
                        1, 1];

nDatasets = numel(dataMainFolders);
dataMainFoldersLabels = cell(size(dataMainFolders));

for d = 1:nDatasets
    dataMainFolders{d} = regexprep(dataMainFolders{d},'[/\\]+$','');
    dataMainFoldersLabels{d} = sprintf('%s_stim%d', ...
        dataMainFolders{d},stimFeatureDataset(d));
end

%% Initialise measurements
% Rows = dataset/feature series; columns = trial presentation positions.

dataLen = zeros(1,nDatasets);
n1ValMax = nan(nDatasets,nTrials);
p2ValMax = nan(nDatasets,nTrials);
n1ValMean = nan(nDatasets,nTrials);
p2ValMean = nan(nDatasets,nTrials);
predcorr = nan(nDatasets,nTrials);
pcorr_nonnorm = nan(nDatasets,nTrials);

%% Analyse results

for iiDataset = 1:nDatasets
    for ii = 1:nTrials
        filename = sprintf('trfOut_Trial_%s_stim%d_trial%03d.mat', ...
            dataMainFolders{iiDataset},stimFeatureDataset(iiDataset),ii);
        filepath = fullfile(resultsDir,filename);

        % Stop this series at the first missing trial position.
        if ~isfile(filepath)
            break
        end
        S = load(filepath,'modelAll','rAllElec');
        modelAll = S.modelAll;
        rAllElec = S.rAllElec;

        % Keep models with weights, then average across participants.
        isThereData = false(size(modelAll));
        for iiModel = 1:numel(modelAll)
            isThereData(iiModel) = ~isempty(modelAll(iiModel).w);
        end
        modelAll = modelAll(isThereData);
        if isempty(modelAll)
            warning('No valid models: %s',filename);
            break
        end
        avgModel = mTRFmodelAvg(modelAll,plotNormFlag);

        if size(avgModel.w,1) ~= 1
            warning('%s: model has %d inputs; skipping single-envelope analysis.', ...
                dataMainFoldersLabels{iiDataset},size(avgModel.w,1));
            break
        end

        % GFP = standard deviation across electrodes at each latency.
        weights = reshape(avgModel.w,numel(avgModel.t),[]);
        t = avgModel.t(:);
        gfp = std(weights');
        gfp = gfp(:);

        % N1: retain the existing 50-120 ms measurement window.
        samples = t >= 50 & t <= 120;
        assert(any(samples),'N1 window unavailable: %s',filename);
        n1ValMax(iiDataset,ii) = max(gfp(samples));
        n1ValMean(iiDataset,ii) = mean(gfp(samples));

        % P2: retain the existing 120-220 ms measurement window.
        samples = t >= 120 & t <= 220;
        assert(any(samples),'P2 window unavailable: %s',filename);
        p2ValMax(iiDataset,ii) = max(gfp(samples));
        p2ValMean(iiDataset,ii) = mean(gfp(samples));

        % Remove unused subject columns, then retain raw and scaled correlation.
        rAllElec(:,all(rAllElec == 0,1)) = [];
        pcorr_nonnorm(iiDataset,ii) = mean(rAllElec(:),'omitnan');
        predcorr(iiDataset,ii) = pcorr_nonnorm(iiDataset,ii) ...
            / prctile(rAllElec(:),95);
        dataLen(iiDataset) = ii;
    end

    %% Normalise GFP measurements across available trials within this series

    if dataLen(iiDataset) > 0
        trials = 1:dataLen(iiDataset);
        n1ValMax(iiDataset,trials) = zscore(n1ValMax(iiDataset,trials));
        p2ValMax(iiDataset,trials) = zscore(p2ValMax(iiDataset,trials));
        n1ValMean(iiDataset,trials) = zscore(n1ValMean(iiDataset,trials));
        p2ValMean(iiDataset,trials) = zscore(p2ValMean(iiDataset,trials));
    end
    fprintf('%s: %d analysed trials\n', ...
        dataMainFoldersLabels{iiDataset},dataLen(iiDataset));
end

%% Save measurements for statistical_test_chunks_trials.m

outputFile = fullfile(scriptFolder,sprintf('%s_trial_measurements.mat',feature));
save(outputFile,'n1ValMax','p2ValMax','n1ValMean','p2ValMean', ...
    'predcorr','pcorr_nonnorm','dataLen','dataMainFoldersLabels', ...
    'dataMainFolders','stimFeatureDataset','feature','nTrials','plotNormFlag');
fprintf('Measurements saved to %s\n',outputFile);



%% Export envelope trials for R
envelope.n1Maximum = n1ValMax;
envelope.p2Maximum = p2ValMax;
envelope.n1Mean = n1ValMean;
envelope.p2Mean = p2ValMean;
envelope.correlation = pcorr_nonnorm;

exportDir = fullfile(scriptFolder,'..','AnalysisScriptsR','data');

exportTrialMeasurements(exportDir,envelope,[],dataMainFoldersLabels);
