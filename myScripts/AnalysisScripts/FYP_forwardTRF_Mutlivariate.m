
%% ============SETUP============
clear all
close all

addpath ../../libs/cnsp_utils
addpath ../../libs/cnsp_utils/cnd
addpath ../../libs/mTRF-Toolbox_v2/mtrf
addpath ../../libs/NoiseTools
addpath ../../libs/eeglab
eeglab

%% ============SELECTING DATASETS & STIMULUS FEATURES============

% dataMainFolders = {'AliceSpeech/', 'FDSpeech_L1/', 'LalorNatSpeech/', 'childStoriesEEG_Sysoeva/', ...
%     'cocktailAttSwitch/', 'cocktailAttSwitch/', 'fNIRS_podcast/', 'hyperscanningAmir_Listening/', ...
%     'podcastListeningEEG/', 'ComedyShowEEG/', 'speechEmotionAdultEEG/', 'speechTrustEEG/'};


dataMainFolders = {'AliceSpeech/', 'LalorNatSpeech/', ...
    'cocktailAttSwitch/', 'cocktailAttSwitch/', 'fNIRS_podcast/', 'hyperscanningAmir_Listening/', ...
    'podcastListeningEEG/', 'ComedyShowEEG/', 'speechEmotionAdultEEG/'};

% ----Env----
envFeatureDataset = [1, 1, ...
                     1, 2, 1, 1, ...
                     1, 1, 1];

% ----Word Onset----
woFeatureDataset = [2, 4, ...
                        3, 4, 3, 4, ...
                        3, 11, 3];

% ----Word Onset (Supersubject)----
% dataMainFolders = {'LalorNatSpeech/', 'cocktailAttSwitch/', 'cocktailAttSwitch/', ...
%                         'podcastListeningEEG/', 'ComedyShowEEG/', 'speechEmotionAdultEEG/'};
% stimFeatureDataset = [4, 3, 4, ...
%                         3, 11, 3];

superSub = false;
combineConditions = true;

featureName = "multivariate";

%% Dataset Paths & Output
scriptFolder = fileparts(mfilename('fullpath'));
dataCNDSubFolder = 'dataCND/';

if superSub
    resultDir = fullfile(scriptFolder, 'resultsChunks', 'superSubject', featureName);
else
    resultDir = fullfile(scriptFolder, 'resultsChunks', featureName);
end

if combineConditions
    resultDir = fullfile(resultDir,'combinedConditions');
end

resultDir = fullfile(resultDir,'avg_matchedComparison');

if ~exist(resultDir, 'dir')
    mkdir(resultDir);
end

for iiDataset = 1:length(dataMainFolders)
    datasetName = dataMainFolders{iiDataset};
    fprintf('\nProcessing dataset: %s\n', datasetName);

    dataMainFolder = fullfile(scriptFolder, '..', '..', 'datasets2', dataMainFolders{iiDataset});
    dataCNDfolder = fullfile(dataMainFolder, 'dataCND');

    % with 'Avg' we compute the mean voltage across the electrodes
    reRefType = 'Avg'; % or 'Mastoids'
    bandpassFilterRange = [1,8]; % Hz

    downFs = [];
    eegFolder = fullfile(dataCNDfolder, '1-8Hz');
    if superSub
        eegFilenames = dir(fullfile(eegFolder, 'pre_dataSub100.mat'));
    else
        eegFilenames = dir(fullfile(eegFolder, 'pre_dataSub*.mat'));
        eegFilenames = eegFilenames(~strcmp({eegFilenames.name}, 'pre_dataSub100.mat'));

        % assert(nSubs == 1, 'pre_dataSub100.mat not found');
    end
    fprintf('Looking in: %s\n', eegFolder);
    fprintf('Folder exists: %d\n', isfolder(eegFolder));
    
    disp(dir(fullfile(eegFolder, '*.mat')));
    nSubs = numel(eegFilenames);

    fprintf('Found %d subjects\n', nSubs);

    if nSubs == 0
        warning('Skipping %s: no EEG files found', datasetName);
        continue
    end

    %% ============The multivariate Temporal Response Function============
    % 0-10s, 10-20s, etc

    %% Load Stim Info
    % Check whether there is one stimulus file for all subjects
    sharedStimFile = fullfile(dataCNDfolder, 'dataStim.mat');

    % All subjects share the same stimulus file (dataStim.mat)
    if isfile(sharedStimFile)
        singleDataStim = true;
        stimFilename = sharedStimFile;
    % All subjects have a seperate stimulus file (dataStim*.mat)
    else
        singleDataStim = false;
        stimFiles = dir(fullfile(dataCNDfolder, 'dataStim*.mat'));

        if isempty(stimFiles)
            error('No stimulus files found for %s', datasetName);
        end

        stimFilename = fullfile(dataCNDfolder, stimFiles(1).name);

    end
    load(stimFilename, 'stim');
    fprintf('Loaded stimulus file: %s\n', stimFilename);

    % Downsampling stim if necessary
    stim.data = cellfun(@double, stim.data, 'UniformOutput', false);
    stim.fs = double(stim.fs);
    downFs = double(downFs);

    %% Standardize condition indices
    
    nStimTrials = size(stim.data, 2);
    
    if isfield(stim, 'condIdxs') && ~isempty(stim.condIdxs)
        conditionValues = stim.condIdxs;
    
    elseif isfield(stim, 'condIdx') && ~isempty(stim.condIdx)

        if strcmp(datasetName, 'speechEmotionAdultEEG/')
            % Pool all 34 trials for the word-onset analysis
            conditionValues = ones(1, size(stim.data, 2));
        else
            conditionValues = stim.condIdx;
        end
    else
        conditionValues = ones(1, nStimTrials);
    end
    
    if iscell(conditionValues)
        if all(cellfun(@(x) isnumeric(x) && isscalar(x), conditionValues))
            conditionValues = cell2mat(conditionValues);
        else
            error('Unsupported condition format in %s', datasetName);
        end
    end
    
    if combineConditions
        conditionValues = ones(1,nStimTrials);
    end
    conditionValues = conditionValues(:)';
    
    % There must be exactly one condition label per trial
    if numel(conditionValues) ~= nStimTrials
        error('%s: %d condition labels for %d stimulus trials', ...
            datasetName, numel(conditionValues), nStimTrials);
    end
    
    % combine conditions
    if combineConditions
        conditionValues = ones(1,nStimTrials);
    end
    stim.condIdxs = conditionValues;

    %% TRF Parameters and time windows
    % hyperparameters
    tmin = -100;
    tmax = 600; % 400 for envelope
    lambdas = [1e-6,1e-3,1e-4,1e-2,1e-1,1e0,1e2,1e3,1e4]; % regularisation param
    dirTRF = 1; % Forward TRF model (direction)

    envIdx = envFeatureDataset(iiDataset);
    woIdx = woFeatureDataset(iiDataset);

    stimIdx = [envIdx, woIdx];

    chunkLength = 10;
    maxChunks = 20;
    
    conditionLabels = unique(stim.condIdxs, 'stable');

    for cond2select = 1:numel(conditionLabels)
        selectedCondition = conditionLabels(cond2select);

        for ii = 1:maxChunks
            fprintf('Condition %d, chunk %d\n', selectedCondition, ii);

            % TRF
            rAll = []; % one prediction correlation per subject (averaged across electrodes)
            rAllElec = []; % prediction correlation for each electrode and subject
            modelAll = struct([]); % TRF model fitted for each subject
            bestLambdas = [];
            rEnvelopeAll = [];
            rEnvelopeAllElec = [];
            bestLambdasEnvelope = [];
            referenceResidualAll = [];
            previousReferences = {};
            selectedTrialIdxAll = {};
            includedSubjectIdx = []; % Ids for subject successfully included
            chanlocs = [];

            wordCountMeanAll = [];
            wordCountStdAll = [];   
            
            %% Loading each subject's EEG and stimulus data
            for sub = 1:nSubs
                toBreak = false;

                subIdx = regexp(eegFilenames(sub).name, '\d+', 'match');
                subIdx = str2double(subIdx{1});

                fprintf('\nProcessing subject %d\n', subIdx);

                eegFilename = fullfile(eegFolder, eegFilenames(sub).name);
                load(eegFilename, 'eeg');

                % Apply Avg even when the source already records another reference.
                previousReference = [];
                if isfield(eeg,'reRef')
                    previousReference = eeg.reRef;
                    eeg = rmfield(eeg,'reRef');
                end
                for tr = 1:numel(eeg.data)
                    eeg.data{tr} = double(eeg.data{tr});
                end
                % making sure every dataset is referenced to the same
                % eeg = cndReref(eeg,reRefType);
                if isfield(eeg,'reRef')
                    eeg = rmfield(eeg,'reRef');
                end

                eeg = cndReref(eeg,reRefType);

                % Check every trial.
                for tr = 1:numel(eeg.data)
                    X = double(eeg.data{tr});
                    scale = max(sqrt(mean(X(:).^2)),eps);

                    assert(max(abs(mean(X,2))) / scale < 1e-6, ...
                        '%s referencing failed for trial %d.', reRefType, tr);
                end

                % Verify every trial numerically, relative to its signal scale.
                referenceResidual = 0;
                for tr = 1:numel(eeg.data)
                    X = eeg.data{tr};
                    assert(~isempty(X) && all(isfinite(X(:))), ...
                        'Empty or non-finite EEG: subject %d, trial %d.',subIdx,tr);
                    signalScale = max(sqrt(mean(X(:).^2)),eps);
                    residual = max(abs(mean(X,2))) / signalScale;
                    assert(residual < 1e-6, ...
                        'Average-reference check failed: subject %d, trial %d.',subIdx,tr);
                    referenceResidual = max(referenceResidual,residual);
                end
                fprintf('Verified Avg reference: maximum relative residual %.3g\n', ...
                    referenceResidual);

                if ~singleDataStim
                    stimFilename = fullfile(dataCNDfolder, sprintf('dataStim%d.mat', subIdx));
                    
                    if ~isfile(stimFilename)
                        warning('Skipping subject %d: stimulus file not found', subIdx)
                        continue
                    end
                    
                    load(stimFilename, 'stim');
                    stim.fs = double(stim.fs);
                end
                
                %% Standardize condition indices
                
                nStimTrials = size(stim.data, 2);
                
                if isfield(stim, 'condIdxs') && ~isempty(stim.condIdxs)
                    conditionValues = stim.condIdxs;
                
                elseif isfield(stim, 'condIdx') && ~isempty(stim.condIdx)
                    conditionValues = stim.condIdx;
                
                else
                    conditionValues = ones(1, nStimTrials);
                end
                
                if iscell(conditionValues)
                    if all(cellfun(@(x) isnumeric(x) && isscalar(x), conditionValues))
                        conditionValues = cell2mat(conditionValues);
                    else
                        error('Unsupported condition format in %s', datasetName);
                    end
                end
                
                if combineConditions
                    conditionValues = ones(1,nStimTrials);
                end
                conditionValues = conditionValues(:)';
                
                % There must be exactly one condition label per trial
                if numel(conditionValues) ~= nStimTrials
                    error('%s: %d condition labels for %d stimulus trials', ...
                        datasetName, numel(conditionValues), nStimTrials);
                end
                
                % combine conditions
                if combineConditions
                    conditionValues = ones(1,nStimTrials);
                end
                stim.condIdxs = conditionValues;

                stimFeature = stim;

                stimFeature.names = stim.names(stimIdx);

                % Combine envelope and word onset for each trial
                stimFeature.data = cell(1, nStimTrials);

                for tr = 1:nStimTrials

                    env = double(stim.data{envIdx, tr}(:));
                    wo = double(stim.data{woIdx, tr}(:));

                    assert(length(env) == length(wo), ...
                        'Envelope and word onset lengths differ');

                    stimFeature.data{tr} = [env, wo];

                end

                if ~isfield(stimFeature, 'condIdxs') || isempty(stimFeature.condIdxs)
                    stimFeature.condIdxs = ones(1, numel(stimFeature.data));
                end

                %% Count words per interval
                originalFs = double(stimFeature.fs);

                wordStart = 1 + round(originalFs * chunkLength * (ii - 1));
                wordEnd = round(originalFs * chunkLength * ii);

                wordCounts = nan(1, numel(stimFeature.data));

                for tr = 1:numel(stimFeature.data)

                    % Second column corresponds to word onset
                    wordSignal = stimFeature.data{tr}(:,2);

                    if wordEnd <= length(wordSignal)

                        wordChunk = wordSignal(wordStart:wordEnd);

                        wordCounts(tr) = nnz(wordChunk);

                    end
                end

                % Match stimulus sampling freq to preprocessed EEG
                eeg.fs = double(eeg.fs);
                stimFeature.fs = double(stimFeature.fs);

                if stimFeature.fs ~= eeg.fs

                    fprintf('Resampling STIM from %g Hz to %g Hz\n', stimFeature.fs, eeg.fs);

                    oldFs = stimFeature.fs;
                    newFs = eeg.fs;

                    for tr = 1:numel(stimFeature.data)
                        stimFeature.data{tr} = resample(double(stimFeature.data{tr}), newFs, oldFs);
                    end

                    stimFeature.fs = newFs;
                end

                assert(stimFeature.fs == eeg.fs, 'EEG and STIM sampling frequencies do not match');

                % Save actual sampling frequency
                downFs = eeg.fs;
                fprintf('EEG fs = %g Hz | STIM fs = %g Hz\n', eeg.fs, stimFeature.fs);

                % Skip subjects where EEG and stimulus trial counts do not match
                if numel(stimFeature.data) ~= numel(eeg.data)
                    warning('Skipping subject %d: STIM has %d trials, EEG has %d trials', subIdx, numel(stimFeature.data), numel(eeg.data));
                    continue
                end

                [stimFeature,eeg] = cndCheckStimNeural(stimFeature,eeg);
                stimFeature = cndNormalise(stimFeature);
                eeg = cndNormalise(eeg);
                [stimFeature,eeg] = cndCutSameLength(stimFeature,eeg);

                %% TRF crossvalidation
                
                sampStart = 1 + eeg.fs * chunkLength * (ii - 1);
                sampEnd = eeg.fs * chunkLength * ii;
                
                % Select trials belonging to the requested condition
                trials2keep = stimFeature.condIdxs == selectedCondition;
                
                % Also require that both EEG and stimulus have enough samples
                for jjTr = 1:numel(eeg.data)
                    if size(eeg.data{jjTr}, 1) < sampEnd || ...
                            size(stimFeature.data{jjTr}, 1) < sampEnd
                        trials2keep(jjTr) = false;
                    end
                end
                
                % Need at least two valid trials for cross-validation
                if nnz(trials2keep) < 2
                    fprintf('Skipping subject %d: fewer than 2 valid trials for condition %d, chunk %d\n', ...
                        subIdx, selectedCondition, ii);
                    continue
                end
                
                selectedTrialIdx = find(trials2keep);

                % Extract the selected, sufficiently long trials
                stimFeature.data = cellfun(@(x) x(sampStart:sampEnd,:), ...
                    stimFeature.data(trials2keep), 'UniformOutput', false); 
                
                eeg.data = cellfun(@(x) x(sampStart:sampEnd,:), ...
                    eeg.data(trials2keep), 'UniformOutput', false);
                
                % All remaining trials are now selected
                wordCounts = wordCounts(trials2keep);
                trials2keep = true(1, numel(eeg.data));

                % cross validation
                assert(size(stimFeature.data{1},2) == 2, 'Expected two stimulus features');  
                [stats,t] = mTRFcrossval( ...
                    stimFeature.data(trials2keep), ... % selected trails
                    eeg.data(trials2keep), ... % corresponding EEG trials
                    eeg.fs, ...    % sampling freq
                    dirTRF, ...    % forward model
                    tmin,tmax, ... % time lag
                    lambdas, ...   % regularization values to evaluate
                    'verbose',0);

                % Calculating optimal lambda
                [maxR,bestLambda] = max(squeeze(mean(mean(stats.r,1),3)));
                if ~isfinite(maxR)
                    warning('Skipping subject %d: invalid cross-validation correlation', subIdx);
                    continue
                end
                %% Envelope-only baseline on exactly the same trial folds
                % Default mTRFcrossval leaves out each cell/trial in turn.
                % Keep the envelope scaling from the joint input unchanged.
                envelopeData = cellfun(@(x) x(:,1),stimFeature.data, ...
                    'UniformOutput',false);
                statsEnvelope = mTRFcrossval( ...
                    envelopeData,eeg.data,eeg.fs,dirTRF,tmin,tmax,lambdas, ...
                    'verbose',0);
                assert(isequal(size(stats.r),size(statsEnvelope.r)), ...
                    'Joint and envelope CV fold dimensions differ.');
                [maxREnvelope,bestLambdaEnvelope] = max( ...
                    squeeze(mean(mean(statsEnvelope.r,1),3)));
                if ~isfinite(maxREnvelope)
                    warning('Skipping subject %d: invalid envelope CV correlation',subIdx);
                    continue
                end

                disp(['r = ',num2str(maxR)])

                rAll(end+1) = maxR;
                rAllElec(:,end+1) = squeeze(mean(stats.r(:,bestLambda,:),1));
                bestLambdas(end+1) = lambdas(bestLambda);

                %% Fit TRF model ith optimal regularisation parameter
                disp('Running mTRFtrain')
                
                % fitting the final TRF model
                model = mTRFtrain( ...
                    stimFeature.data(trials2keep), ... % signals from selected trials
                    eeg.data(trials2keep), ... % eeg signals from those trials
                    eeg.fs, ... % sampling freq
                    dirTRF, ... % forward model
                    tmin, tmax, ... % time lag
                    lambdas(bestLambda), ... % regularisation
                    'verbose', 0); % disale detailed output
                % output: 
                % - model.w = estimated TRF weights
                % - model.t = time lags
                % - model.b = intercept
                assert(size(model.w,1) == 2, 'Expected two sets of TRF weights');

                %% Store TRF model
                if isempty(modelAll)
                    modelAll = model;

                    if isfield(eeg,'chanlocs') && ~isempty(eeg.chanlocs)
                        chanlocs = eeg.chanlocs;
                    else
                        chanlocs = [];
                    end
                else
                    modelAll(end+1) = model;
                end

                rEnvelopeAll(end+1) = maxREnvelope;
                rEnvelopeAllElec(:,end+1) = squeeze( ...
                    mean(statsEnvelope.r(:,bestLambdaEnvelope,:),1));
                bestLambdasEnvelope(end+1) = lambdas(bestLambdaEnvelope);
                referenceResidualAll(end+1) = referenceResidual;
                previousReferences{end+1} = previousReference;
                selectedTrialIdxAll{end+1} = selectedTrialIdx;
                fprintf('Joint r = %.5f | envelope r = %.5f | difference = %.5f\n', ...
                    maxR,maxREnvelope,maxR-maxREnvelope);

                includedSubjectIdx(end+1) = subIdx;
                disp(['Mean r = ',num2str(mean(rAll))])
                
                selectedWordCounts = wordCounts(trials2keep);
                meanWords = mean(selectedWordCounts, 'omitnan');
                stdWords = std(selectedWordCounts, 0, 'omitnan');
                
                wordCountMeanAll(end+1) = meanWords;
                wordCountStdAll(end+1) = stdWords;

                fprintf('Mean words per trial: %.2f +/- %.2f\n', meanWords, stdWords);
            end
            
            %% Saving the TRF results
            if isempty(modelAll)
                fprintf(['No subjects available for condition %d, chunk %d. ' ...
                         'Stopping this condition.\n'], ...
                         selectedCondition, ii);
                break
            end
            
            filename = sprintf( ...
                'trfOut_%dsChunk_%s_cond%d_env%d_wo%d_%d.mat', ...
                chunkLength, ...
                char(strip(string(dataMainFolders{iiDataset}), '/')), ...
                selectedCondition, envIdx, woIdx, ii);
            
            featureNames = {'Env', 'Wo'};
            deltaRAllElec = rAllElec - rEnvelopeAllElec;
            comparisonMethod = 'Matched leave-one-trial-out CV; lambda selected separately per model';

            save(fullfile(resultDir, filename), ...
                'chanlocs', 'modelAll', 'rAll', 'rAllElec', ...
                'rEnvelopeAll','rEnvelopeAllElec','deltaRAllElec', ...
                'bestLambdasEnvelope','comparisonMethod','selectedTrialIdxAll', ...
                'referenceResidualAll','previousReferences', ...
                'bandpassFilterRange', 'downFs', 'reRefType', ...
                'dataMainFolder', 'nSubs', 'stimIdx', ...
                'envIdx', 'woIdx', 'featureNames', ...
                'tmin', 'tmax', 'lambdas', 'includedSubjectIdx', ...
                'wordCountMeanAll', 'wordCountStdAll', ...
                'bestLambdas', 'chunkLength', 'ii', ...
                'selectedCondition', 'combineConditions', 'superSub');
            end
    end
    fprintf(resultDir)
end