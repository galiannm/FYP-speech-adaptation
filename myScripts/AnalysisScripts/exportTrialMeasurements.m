function exportDir = exportTrialMeasurements(exportRoot,measurements,beforeZ,labels,dataLen,metadata)
%EXPORTTRIALMEASUREMENTS Wide CSVs: condition rows, trial1..N columns.
% Export all configured conditions; NaN cells represent missing measurements.
% No re-normalisation, model fitting, plot limits or statistical tests here.

fields = {'n1Maximum','p2Maximum','n1Mean','p2Mean','correlation'};
shape = size(measurements.correlation);
assert(shape(1) == numel(labels) && shape(1) == numel(dataLen), ...
    'One label and trial count are required per condition.');

assert(numel(unique(string(labels))) == numel(labels),'Condition labels must be unique.');
assert(all(dataLen >= 0 & dataLen <= shape(2) & dataLen == fix(dataLen)), ...
    'Processed trial counts must be valid integer column counts.');

for k = 1:numel(fields)
    assert(isequal(size(measurements.(fields{k})),shape),'Measurement dimensions differ.');
end

included = dataLen(:) > 0;
assert(any(included),'No processed conditions to export.');

% Unique folders preserve previous exports and their provenance.
if ~isfolder(exportRoot), mkdir(exportRoot); end
exportDir = tempname(exportRoot);
[~,uniqueSuffix] = fileparts(exportDir);
exportDir = fullfile(exportRoot,[char(datetime('now','Format','yyyyMMdd_HHmmss')),'_',uniqueSuffix]);
mkdir(exportDir);

trialNames = cellstr(compose('trial%d',1:shape(2)));
variants = {'maximum','mean'};
fieldSets = {{'n1Maximum','p2Maximum'},{'n1Mean','p2Mean'}};
fileNames = {'N1trials.csv','P2trials.csv','predcorrtrials.csv'};

for variant = 1:2
    folder = fullfile(exportDir,variants{variant});
    mkdir(folder);
    rawFolder = fullfile(folder,'before_zscore');
    mkdir(rawFolder);
    variantFields = [fieldSets{variant},{'correlation'}];
    for metric = 1:3
        values = measurements.(variantFields{metric});
        writeMeasurements(values,fullfile(folder,fileNames{metric}));
        if metric < 3
            rawValues = beforeZ.(variantFields{metric});
            assert(isequal(size(rawValues),shape),'Before-z-score dimensions differ.');
            writeMeasurements(rawValues,fullfile(rawFolder,fileNames{metric}));
        end
    end
end

counts = table(string(labels(:)),dataLen(:),included, 'VariableNames',{'condition','analysed_trials','included'});

writetable(counts,fullfile(exportDir,'condition_counts.csv'));

metadata.commonTrialCount = min(dataLen(included));
metadata.conditionCount = sum(included);
metadata.exportedAt = char(datetime('now','TimeZone','Europe/Dublin','Format','yyyy-MM-dd HH:mm:ss Z'));
metadata.missingValues = 'NaN CSV cells; conditions with zero analysed trials are retained for transparency';
metadata.units = 'GFP tables are z-scored; before_zscore tables retain fitted-weight GFP scale; correlation is a scaled score, not raw Pearson r';

fid = fopen(fullfile(exportDir,'metadata.json'),'w');
assert(fid ~= -1,'Unable to write export metadata.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(metadata,'PrettyPrint',true));

    function writeMeasurements(values,filename)
        for row = 1:shape(1)
            values(row,dataLen(row)+1:end) = NaN;
        end
        values(~isfinite(values)) = NaN;
        output = [table(string(labels(:)),'VariableNames',{'condition'}), ...
            array2table(values,'VariableNames',trialNames)];
        writetable(output,filename);
    end
end
