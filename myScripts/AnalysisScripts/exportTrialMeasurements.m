function exportTrialMeasurements(exportDir,envelope,wordOnset,labels)

    if ~isfolder(exportDir), mkdir(exportDir); end

    %% Envelope trial measurements
    if ~isempty(envelope)
        folder = fullfile(exportDir,'envelope');
        if ~isfolder(folder), mkdir(folder); end

        writeCsv(envelope.n1Maximum,labels,fullfile(folder,'N1maximum.csv'));
        writeCsv(envelope.p2Maximum,labels,fullfile(folder,'P2maximum.csv'));
        writeCsv(envelope.n1Mean,labels,fullfile(folder,'N1mean.csv'));
        writeCsv(envelope.p2Mean,labels,fullfile(folder,'P2mean.csv'));
        writeCsv(envelope.correlation,labels,fullfile(folder,'prediction_corr.csv'));
    end

    %% Envelope chunk measurements
    scriptFolder = fileparts(mfilename('fullpath'));
    projectRoot = fileparts(fileparts(scriptFolder));

    S = load(fullfile(projectRoot,'chuncksAnalysis', ...
        'resultsChunks','timeAnalysis_summary.mat'));

    folder = fullfile(exportDir,'envelope_chunks');
    if ~isfolder(folder), mkdir(folder); end

    chunkLabels = S.dataMainFoldersLabels;

    writeCsv(S.n1Val,chunkLabels,fullfile(folder,'N1mean.csv'));
    writeCsv(S.p2Val,chunkLabels,fullfile(folder,'P2maximum.csv'));
    writeCsv(S.pcorr_nonnorm,chunkLabels, ...
        fullfile(folder,'prediction_corr.csv'));

    %% Word-onset chunk measurements
    if ~isempty(wordOnset)
        folder = fullfile(exportDir,'wordOnset');
        if ~isfolder(folder), mkdir(folder); end

        writeCsv(wordOnset.n400Peak,labels,fullfile(folder,'peakn400.csv'));
        writeCsv(wordOnset.n400Mean,labels,fullfile(folder,'meann400.csv'));
        writeCsv(wordOnset.correlation,labels,fullfile(folder,'prediction_corr.csv'));
    end

end % Ends exportTrialMeasurements

function writeCsv(values,labels,filename)

    columns = cellstr(compose('position%d',1:size(values,2)));

    output = [table(string(labels(:)),'VariableNames',{'condition'}), ...
        array2table(values,'VariableNames',columns)];

    writetable(output,filename);

end