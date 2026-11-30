function [summary, details] = trialFriedmanSummary(n1Data,p2Data,corrData,labels)

assert(isequal(size(n1Data),size(p2Data),size(corrData)), ...
    'Measurement arrays must have matching sizes.');
assert(size(n1Data,1) == numel(labels),'Provide one label per condition.');

data = {n1Data,p2Data,corrData};
Metric = ["N1";"P2";"Prediction correlation"];
Conditions = zeros(3,1);
Trials = repmat(size(n1Data,2),3,1);
PValue = nan(3,1);
details = cell(3,1);

for metric = 1:3
    complete = all(isfinite(data{metric}),2);
    values = data{metric}(complete,:);
    Conditions(metric) = sum(complete);
    details{metric} = struct('includedLabels',{labels(complete)}, ...
        'excludedLabels',{labels(~complete)},'anovaTable',[]);
    if any(~complete)
        warning('trialFriedmanSummary:IncompleteBlocks', ...
            '%s: excluding %d incomplete conditions from this test; see details.', ...
            Metric(metric),sum(~complete));
    end
    if size(values,1) < 2 || size(values,2) < 2
        warning('trialFriedmanSummary:InsufficientData', ...
            '%s needs at least two complete conditions and two trial positions.',Metric(metric));
        continue
    end
    if all(all(values == values(:,1)))
        warning('trialFriedmanSummary:NoRankVariation', ...
            '%s: all conditions are constant across trials; Friedman test is undefined.',Metric(metric));
        continue
    end
    [PValue(metric),testTable] = friedman(values,1,'off');
    details{metric}.anovaTable = testTable;
end
summary = table(Metric,Conditions,Trials,PValue);
end
