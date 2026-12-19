%% Filter raw hctsa output (EEG at 128 Hz, 0.75-30 Hz)
clear;
clc;

load('C:\Users\User\Documents\DreamEEG HCTSA\HCTSA.mat', ...
    'TS_DataMat', 'TS_Quality', 'Operations');

% false keeps restored infinities in otherwise eligible feature columns.
% Set true for analyses that require finite inputs, including classification.
excludeInfColumns = false;

assert(isequal(size(TS_DataMat), size(TS_Quality)), ...
    'TS_DataMat and TS_Quality must have identical dimensions.');
assert(size(TS_DataMat,2) == height(Operations), ...
    'Each feature column must have one matching row in Operations.');
assert(isfloat(TS_DataMat) && isreal(TS_DataMat), ...
    'Expected a real floating-point TS_DataMat.');
assert(all(ismember(TS_Quality(:), 0:4)), ...
    'Unexpected quality code. Check unique(TS_Quality) before filtering.');

%% Restore errors and NaNs in a working copy
% Quality 1 = fatal error, 2 = NaN. Leave valid zeros (quality 0) alone.
mask = (TS_Quality == 1 | TS_Quality == 2);
TS_DataMat_filled = TS_DataMat;
TS_DataMat_filled(mask) = NaN;

checkNaN = any(isnan(TS_DataMat_filled), 1);
NaN_total = sum(checkNaN);

%% Restore signed infinities before testing for constant features
% hctsa quality labels follow the "Quality labels" table in the hctsa manual.
% https://time-series-features.gitbook.io/hctsa-manual/installing-and-using-hctsa/setup/hctsa_structure
TS_DataMat_filled(TS_Quality == 3) = Inf;
TS_DataMat_filled(TS_Quality == 4) = -Inf;

checkInf = any(isinf(TS_DataMat_filled), 1);
Inf_total = sum(checkInf);  % Number of columns containing either sign
fprintf('Quality flags: %d +Inf and %d -Inf entries.\n', ...
    nnz(TS_Quality == 3), nnz(TS_Quality == 4));
fprintf('%d columns contain infinities. %d also contain errors or NaNs.\n', ...
    Inf_total, nnz(checkInf & checkNaN));

%% Identify constants across all time series for each feature
% Exact equality avoids computing a standard deviation on infinite values.
constant_features = ~checkNaN & all(TS_DataMat_filled == TS_DataMat_filled(1,:), 1);
constant_total = sum(constant_features);

%% Identify columns to omit
bad_featurecolumns = constant_features | checkNaN;
if excludeInfColumns
    bad_featurecolumns = bad_featurecolumns | checkInf;
end
badfeature_indices = find(bad_featurecolumns);
badfeature_indices = badfeature_indices(:);

%% Apply the same column selection to the corrected data and operation metadata
featureIDs_removed = Operations(bad_featurecolumns, :);
Operations_postfilter = Operations(~bad_featurecolumns, :);
filtered_output = TS_DataMat_filled(:, ~bad_featurecolumns);  % No normalization

assert(size(filtered_output,2) == height(Operations_postfilter), ...
    'Feature columns and operation rows are misaligned.');
assert(~any(isnan(filtered_output(:))), 'NaNs remain after filtering.');
fprintf('Removed %d columns, including %d constant features. Retained %d columns.\n', ...
    numel(badfeature_indices), constant_total, size(filtered_output,2));
if excludeInfColumns
    assert(all(isfinite(filtered_output(:))), 'Nonfinite values remain after filtering.');
elseif any(isinf(filtered_output(:)))
    fprintf('Retained %d columns with Inf or -Inf. Set excludeInfColumns = true for finite inputs.\n', ...
        nnz(checkInf & ~bad_featurecolumns));
end

%% Optional save (uncomment to save in the current folder)
% save('Filtered_output_and_operations.mat', 'filtered_output', 'Operations_postfilter');
