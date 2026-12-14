%% Participant-median classification and label-permutation testing

% Run the participant-median classifier first, using the same data files.
% Each row of sig_level is a retained electrode. Each column is a feature
% in filtered_output. The full-data Stage 2 classifiers are left untouched.
clear;
clc;

%% 1. Load the same inputs as the classification script
dataFile = 'C:\Users\User\Documents\DreamEEG HCTSA\Filtered_output_and_operations.mat'; % change all to custom location on device
load(dataFile, 'filtered_output', 'Operations_postfilter');
load('channels_excluded.mat');
load('Variable_list.mat');
load('channel_names.mat');
load('classification_accuracies.mat', 'chan_feat_accuracies');

% Analysis settings
nPerm = 100000;      % higher = more computational load
seed = 42;           % Reproduce the same sequence of shuffles
alpha = 0.05;        % p-value
blockSize = 32;      % Number of features processed together to limit memory use
makePlots = true;

% Stage 1 design
nParticipants = 9;
nPerCondition = 3;
nEpochs = 2 * nPerCondition;              % Six epochs per participant
nTrials = nParticipants * nEpochs;        % 54 held-out predictions per feature
nFeatures = size(filtered_output, 2);

% Leave empty to shuffle the six labels within each participant.
% For matched pairs only, supply 54 numeric pair IDs in subject_ID row order.
% Each pair must contain one DR and one NR. IDs can repeat across participants.
pairID = [];

%% 2. Check inputs and retain the 19 study electrodes
subject_ID = subject_ID(:);
dream_status = dream_status(:);
channel_list = channel_list(:);
channels = channels(:);

assert(nPerm >= 1 && nPerm == fix(nPerm), 'nPerm must be a positive integer.');
assert(blockSize >= 1 && blockSize == fix(blockSize), 'blockSize must be a positive integer.');
assert(isequal(unique(subject_ID), (1:nParticipants)') && numel(subject_ID) == nTrials, ...
    'Expected 54 epochs from participants 1 through 9.');
assert(numel(dream_status) == nTrials && all(ismember(dream_status, [0 1])), ...
    'Each epoch needs one label (DR = 1, NR = 0).');
assert(isreal(filtered_output) && numel(channel_list) == size(filtered_output, 1), ...
    'Check the feature values and the channel label for each data row.');
assert(numel(unique(channels)) == numel(channels) && size(channel_names, 1) == numel(channels), ...
    'Check the original channel IDs and names.');
assert(isequal(size(chan_feat_accuracies), [numel(channels), nFeatures]), ...
    'The saved accuracies must cover the full set of channels and features.');
assert(height(Operations_postfilter) == nFeatures, 'Each feature needs one operation row.');

if ~isempty(pairID)
    pairID = pairID(:);
    assert(isnumeric(pairID) && numel(pairID) == nTrials && all(isfinite(pairID)), ...
        'Provide one finite numeric pair ID per epoch.');
end

% For Stage 2, original_channel_rows(ch) locates the corresponding row
% in the full threshold_matrix and direction_matrix.
original_channel_rows = (1:numel(channels))';
original_channel_rows(channels_to_exclude) = [];
channel_names = channel_names(original_channel_rows, :);
chan_feat_accuracies = chan_feat_accuracies(original_channel_rows, :);
nChannels = numel(original_channel_rows);
assert(nChannels == 19, 'Expected 19 retained channels.');

%% 3. Generate balanced labels once for all electrodes, features and folds

% Each row of patterns is one of the 20 ways to label three of six epochs DR.
% assignment(draw, participant) gives the row of patterns for that participant.
% Row 1 holds the actual labels. Rows 2 through nPerm + 1 hold random draws.

rng(seed, 'twister');
[patterns, assignment, epochRows] = generateLabels(subject_ID, dream_status, ...
    pairID, nParticipants, nEpochs, nPerCondition, nPerm);

observedAssignment = assignment(1, :);
permutedAssignments = assignment(2:end, :);

%% 4. Reproduce the saved LOOCV accuracies before starting the long run

% Each participant contributes six predictions. Averaging the nine individual
% accuracies therefore gives the same result as dividing total correct by 54.

channelRows = zeros(nTrials, nChannels);
nCorrect = zeros(nChannels, nFeatures);

for ch = 1:nChannels
    originalRow = original_channel_rows(ch);
    rows = find(channel_list == channels(originalRow));
    assert(numel(rows) == nTrials, 'Unexpected epoch count at retained channel %d.', ch);
    channelRows(:, ch) = rows;

    channelData = filtered_output(rows, :);
    assert(all(isfinite(channelData(:))), 'Invalid feature value at retained channel %d.', ch);
    nCorrect(ch, :) = countCorrectLOOCV(channelData, epochRows, patterns, observedAssignment);

    savedAccuracy = chan_feat_accuracies(ch, :);
    observedAccuracy = 100 * nCorrect(ch, :) / nTrials;
    mismatch = ~isfinite(savedAccuracy) | abs(observedAccuracy - savedAccuracy) > 1e-7;
    if any(mismatch)
        firstMismatch = find(mismatch, 1);
        error(['Observed LOOCV mismatch at original channel row %d, feature %d. ' ...
            'Check input order and rerun the participant-median classifier.'], ...
            originalRow, firstMismatch);
    end
end
fprintf('Verified all %d observed channel-feature accuracies.\n', numel(nCorrect));

%% 5. Refit all nine folds for each permutation
% Count ties as well as higher scores. Comparing integer counts avoids rounding
% percentages. Each feature has its own comparison at each electrode.
exceedances = zeros(nChannels, nFeatures);
null_hist = zeros(nChannels, nTrials + 1);
countEdges = -0.5:1:(nTrials + 0.5);
timerStart = tic;

for ch = 1:nChannels
    channelData = filtered_output(channelRows(:, ch), :);

    for firstFeature = 1:blockSize:nFeatures
        lastFeature = min(firstFeature + blockSize - 1, nFeatures);
        cols = firstFeature:lastFeature;

        % Rows are permutations and columns are features in the current block.
        nullCorrect = countCorrectLOOCV(channelData(:, cols), epochRows, ...
            patterns, permutedAssignments);
        exceedances(ch, cols) = sum(nullCorrect >= nCorrect(ch, cols), 1);

        % Only the descriptive histogram combines results across features.
        null_hist(ch, :) = null_hist(ch, :) + histcounts(nullCorrect(:), countEdges);
    end

    assert(sum(null_hist(ch, :)) == nFeatures * nPerm, 'Incomplete null histogram.');
    fprintf('Channel %d/%d complete. Elapsed %.1f min.\n', ch, nChannels, toc(timerStart)/60);
end

%% 6. Calculate one-sided permutation p-values
% Include the observed assignment once in both numerator and denominator.
sig_level = (1 + exceedances) ./ (nPerm + 1);
candidate_mask = sig_level < alpha;

%% 7. Collect candidate feature columns and their corresponding p-values
% sig_features_perchannel{ch, 1} contains column indices in filtered_output.
% sig_features_perchannel{ch, 2} contains the electrode number.
% sig_values_perchannel{ch} lists p-values in the same order as the indices.
sig_features_perchannel = cell(nChannels, 2);
sig_values_perchannel = cell(nChannels, 1);

for ch = 1:nChannels
    sig_features = find(candidate_mask(ch, :));
    sig_features_perchannel{ch, 1} = sig_features;
    sig_values_perchannel{ch} = sig_level(ch, sig_features);
end
sig_features_perchannel(:, 2) = channel_names(:, 2);
candidate_count = sum(candidate_mask, 2);

%% 8. Save the results before plotting
% Running this section replaces any earlier results file with the same name.
save('Stage1_permutation_results.mat', ...
    'sig_level', 'candidate_mask', 'candidate_count', ...
    'sig_features_perchannel', 'sig_values_perchannel', 'chan_feat_accuracies', ...
    'original_channel_rows', 'channel_names', 'Operations_postfilter', 'nCorrect', ...
    'exceedances', 'null_hist', 'nPerm', 'seed', 'alpha', 'patterns', 'assignment', ...
    'subject_ID', 'dream_status', 'pairID', 'epochRows');
fprintf('Retained %d of %d pairs at uncorrected p < %.3f.\n', ...
    nnz(candidate_mask), numel(candidate_mask), alpha);

%% 9. Plot candidate counts and accuracy distributions
% To redraw from saved results, load Stage1_permutation_results.mat, set
% makePlots = true and run this section alone.
if makePlots
    addpath('C:\Users\User\Documents\DreamEEG HCTSA\plot_topography');
    load('custom_locations.mat', 'custom_locations');
    nChannels = numel(candidate_count);
    nTrials = numel(dream_status);
    countEdges = -0.5:1:(nTrials + 0.5);
    accuracyAxis = (0:nTrials) * 100 / nTrials;

    % Align the count plot and scalp map with the electrode coordinates.
    electrodeIDs = cell2mat(channel_names(:, 2));
    keep = ismember(custom_locations.Number, electrodeIDs);
    custom_locations = custom_locations(keep, :);
    [found, sortIdx] = ismember(custom_locations.Number, electrodeIDs);
    assert(all(found) && numel(unique(sortIdx)) == nChannels && numel(sortIdx) == nChannels, ...
        'Check electrode numbers in custom_locations and channel_names.');
    sig_features_perchannel_reordered = sig_features_perchannel(sortIdx, :);
    count_vector_forplot = candidate_count(sortIdx).';

    % Candidate count per electrode
    figure('Color', 'white');
    plot(1:nChannels, count_vector_forplot, '.-', 'MarkerSize', 15);
    xticks(1:nChannels);
    xticklabels(custom_locations.labels);
    xlabel('Channel');
    ylabel('Number of candidate features');
    title(sprintf('Stage 1 candidates per channel (uncorrected p < %g)', alpha));

    % Mean number of features at each accuracy across all random draws
    figure('Color', 'white');
    for ch = 1:nChannels
        subplot(5, 4, ch);
        observedHistogram = histcounts(nCorrect(ch, :), countEdges);
        meanNullHistogram = null_hist(ch, :) / nPerm;
        plot(accuracyAxis, observedHistogram, 'b');
        hold on;
        plot(accuracyAxis, meanNullHistogram, 'Color', [0.466 0.674 0.188]);
        title(string(channel_names(ch, 1)));
        xlim([0 100]);
        if ch == 1
            xlabel('Accuracy (%)');
            ylabel('Feature count');
            legend('Observed', 'Permutation mean');
        end
    end

    % Scalp map using the existing plotting function
    if exist('plot_topography_nosmooth', 'file') == 2
        ch_list = custom_locations{:, 2};
        figure('Color', 'white');
        [fig, ch_x, ch_y] = plot_topography_nosmooth(ch_list, count_vector_forplot, ...
            true, custom_locations, false, true, 1000);
        hold on;
        scatter(ch_x, ch_y, 150, count_vector_forplot, 'filled');
        title('Stage 1 candidate features per channel');
    end
end

%% Local function | Generate the observed and shuffled label assignments
function [patterns, assignment, epochRows] = generateLabels(subject_ID, dream_status, ...
        pairID, nParticipants, nEpochs, nPerCondition, nPerm)

    drPositions = nchoosek(1:nEpochs, nPerCondition);
    nPatterns = size(drPositions, 1);
    patterns = false(nPatterns, nEpochs);
    for k = 1:nPatterns
        patterns(k, drPositions(k, :)) = true;
    end

    assignment = zeros(nPerm + 1, nParticipants);
    epochRows = zeros(nEpochs, nParticipants);

    for participant = 1:nParticipants
        rows = find(subject_ID == participant);
        labels = dream_status(rows);
        assert(numel(rows) == nEpochs && sum(labels) == nPerCondition, ...
            'Participant %d must have exactly 3 DR and 3 NR epochs.', participant);
        epochRows(:, participant) = rows;
        assignment(1, participant) = find(all(patterns == labels.', 2));

        % By default, each of the 20 balanced patterns is equally likely.
        allowed = true(nPatterns, 1);
        if ~isempty(pairID)
            % In paired mode, keep only patterns with one DR per matched pair.
            participantPairs = pairID(rows);
            ids = unique(participantPairs);
            assert(numel(ids) == nPerCondition, ...
                'Expected three matched pairs for participant %d.', participant);
            for j = 1:numel(ids)
                inPair = participantPairs == ids(j);
                assert(nnz(inPair) == 2 && sum(labels(inPair)) == 1, ...
                    'Each matched pair must contain one DR and one NR.');
                allowed = allowed & (sum(patterns(:, inPair), 2) == 1);
            end
        end

        options = find(allowed);
        draws = randi(numel(options), nPerm, 1);
        assignment(2:end, participant) = options(draws);
    end
end

%% Local function | Count correct held-out predictions for each feature
function correct = countCorrectLOOCV(channelData, epochRows, patterns, assignment)
    % The same function scores the observed labels and the permutations.
    % Each output row is one assignment and each column is one feature.
    [nAssignments, nParticipants] = size(assignment);
    [nPatterns, nEpochs] = size(patterns);
    nFeatures = size(channelData, 2);

    % A. Calculate each participant's condition medians for all 20 patterns.
    % Reuse these values whenever a permutation draws the same pattern.
    participant_median_df = zeros(nAssignments, nFeatures, nParticipants, 'like', channelData);
    participant_median_dl = zeros(nAssignments, nFeatures, nParticipants, 'like', channelData);

    for participant = 1:nParticipants
        values = channelData(epochRows(:, participant), :);
        drMedians = zeros(nPatterns, nFeatures, 'like', channelData);
        nrMedians = zeros(nPatterns, nFeatures, 'like', channelData);

        for k = 1:nPatterns
            isDR = patterns(k, :);
            drMedians(k, :) = median(values(isDR, :), 1);
            nrMedians(k, :) = median(values(~isDR, :), 1);
        end

        patternIDs = assignment(:, participant);
        participant_median_df(:, :, participant) = drMedians(patternIDs, :);
        participant_median_dl(:, :, participant) = nrMedians(patternIDs, :);
    end

    % B. Fit each fold using only the eight training participants.
    % Dimension 3 indexes participants. Each assignment has its own classifier.
    correct = zeros(nAssignments, nFeatures);
    for test_participant = 1:nParticipants
        training_participants = (1:nParticipants) ~= test_participant;
        median_dreamful = median(participant_median_df(:, :, training_participants), 3);
        median_dreamless = median(participant_median_dl(:, :, training_participants), 3);
        threshold = (median_dreamful + median_dreamless) / 2;
        higherMeansDR = median_dreamful > median_dreamless;

        % C. Score the six held-out epochs against this assignment's labels.
        % Equal medians give direction -1. A threshold tie always predicts DR.
        testLabels = patterns(assignment(:, test_participant), :);
        for epoch = 1:nEpochs
            testValue = channelData(epochRows(epoch, test_participant), :);
            predictDR = (higherMeansDR & (testValue >= threshold)) | ...
                       (~higherMeansDR & (testValue <= threshold));
            correct = correct + (predictDR == testLabels(:, epoch));
        end
    end
end
