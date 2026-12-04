%% Generate random direction consistency outcomes per participant to estimate the permutation null distribution (EEG param.: 0.75-30Hz, 128Hz Fs)
% Here we use a more manual method, computing histograms of consistencies for each
% participant and then an average across participants

clear;
clc;

load('D:\DREAMEEG_hctsa\Corrected Bandpassfiltered data and cleaned scripts\Filtered_output_and_operations.mat');
load('D:\DREAMEEG_hctsa\Corrected Bandpassfiltered data and cleaned scripts\directions_and_thresholds.mat');

main_matrix = BF_NormalizeMatrix(filtered_output,'mixedSigmoid');
% AMENDED: retain the original feature-column mapping.
feature_columns_original = 1:size(main_matrix,2);
check_constvalues = find(std(main_matrix)==0);
feature_columns_original(check_constvalues) = [];
main_matrix(:,check_constvalues) = [];
direction_matrix(:,check_constvalues) = [];
Operations_postfilter(check_constvalues,:) = [];

%% Variables List

load("Variable_list.mat");
load("channels_excluded.mat");
load("channel_names.mat");

% Set the number of random draws once, before the channel loop.
nPerms = 100000;
% rng(1); % Optional: uncomment for reproducible random draws.

% Basic checks for the existing six-epoch, three-per-condition design.
subject_ID = subject_ID(:);
dream_status = dream_status(:);
assert(numel(subject_ID) == numel(dream_status), 'Check epoch label lengths.');
assert(all(ismember(dream_status,[0 1])), 'Expected DR=1 and NR=0.');
assert(isequal(sort(unique(subject_ID)),sort(nParticipants(:))), ...
    'nParticipants must list every participant ID exactly once.');
assert(size(direction_matrix,1) == length(channels) && ...
       size(direction_matrix,2) == size(main_matrix,2), ...
    'Direction rows must match channels; columns must match retained features.');
% Rows in direction_matrix must follow channels order; epoch rows within each
% extracted channel must follow subject_ID and dream_status order.
% Retain a threshold for each channel-feature pair.
nFeatures = size(main_matrix,2);
assert(nFeatures > 0 && ~isempty(channels), 'No channels or features available.');
assert(isreal(main_matrix) && all(isfinite(main_matrix(:))), ...
    'Feature values must be finite and real before computing consistency.');
assert(all(ismember(direction_matrix(:),[-1 1])), ...
    'Each direction must be +1 or -1.');
sig_threshold_perchan = nan(length(channels),nFeatures);

% AMENDED: full distributions for the selected feature across ALL channels.
% Every other feature is also retained EXACTLY via DC_all_perms_allchan and
% perm_idx. Run view_permuted_consistency.m to expand any feature later.
% No helper calls, new random draws, or rounding are needed to recover values.
% Thresholds are calculated for ALL features and channels.
channel_to_plot = length(channels); % Position in channels
feature_to_plot = 1; % Column AFTER removing constant features above
assert(isscalar(channel_to_plot) && ismember(channel_to_plot,1:length(channels)));
assert(isscalar(feature_to_plot) && ismember(feature_to_plot,1:nFeatures));

all_perms = nchoosek(1:6,3); % 20 possible assignments of three DR labels
% Independent draws for each participant, shared across features/channels.
perm_idx = randi(size(all_perms,1),length(nParticipants),nPerms);
% AMENDED: restore the original output names for feature_to_plot.
permutedConsistency_allp_allchan = cell(length(channels),1);
permutedConsistency_allparticipants_allchan = zeros(length(channels),nPerms);
% Each cell below is 20 assignments x features x participants.
DC_all_perms_allchan = cell(length(channels),1);

%% All channel's Data Matrix

for channel = 1:length(channels)
    onechannel = find(channel_list == channels(channel));
    chandata = main_matrix(onechannel,:);
    assert(size(chandata,1) == numel(subject_ID), ...
        'Channel epoch count must match subject_ID.');
    direction_F7 = direction_matrix(channel,:); % Directions for CURRENT channel

    % Cache scores for 20 assignments, every feature and participant.
    DC_all_perms = zeros(size(all_perms,1),nFeatures,length(nParticipants));

    for p = 1:length(nParticipants)
        pid = nParticipants(p);
        rows = find(subject_ID == pid);
        rowdata = chandata(rows,:);
        assert(size(rowdata,1) == 6 && ...
            sum(dream_status(rows) == 1) == 3 && ...
            sum(dream_status(rows) == 0) == 3, ...
            'Each participant must have exactly six epochs: three DR and three NR.');

        for k = 1:size(all_perms,1)
            selected_perm = all_perms(k,:);
            labels = zeros(6,1);
            labels(selected_perm) = 1;
            dreamful_data = rowdata(labels == 1,:);
            dreamless_data = rowdata(labels == 0,:);
            DNVs = getDNV(dreamful_data,dreamless_data); % 9 x nFeatures
            assert(isequal(size(DNVs),[9 nFeatures]) && ...
                all(isfinite(DNVs(:))), 'Expected nine finite DNVs per feature.');

            % Keep your ORIGINAL helper; pass one feature at a time.
            for feature = 1:nFeatures
                DC_all_perms(k,feature,p) = getConsistency2r( ...
                    DNVs(:,feature),direction_F7(feature));
            end
        end
    end

    % AMENDED: keep the complete score lookup for this channel.
    DC_all_perms_allchan{channel} = DC_all_perms;

    % Process one feature's null distribution at a time.
    % Avoid storing participant x permutation x feature x channel arrays.
    DC_null_all = zeros(length(nParticipants),nPerms);
    for feature = 1:nFeatures
        for p = 1:length(nParticipants)
            scores = DC_all_perms(:,feature,p);
            DC_null_all(p,:) = reshape(scores(perm_idx(p,:)),1,nPerms);
        end
        permutedConsistency_allparticipants = mean(DC_null_all,1);
        sig_threshold_perchan(channel,feature) = ...
            prctile(permutedConsistency_allparticipants,95);

        % AMENDED: retain participant values AND group means for all channels.
        if feature == feature_to_plot
            permutedConsistency_allp_allchan{channel} = DC_null_all;
            permutedConsistency_allparticipants_allchan(channel,:) = ...
                permutedConsistency_allparticipants;
        end
    end
    fprintf('Completed channel %d of %d\n',channel,length(channels));
end

%% AMENDED: save distributions automatically BEFORE plotting
% Output is in the current MATLAB folder. Re-running replaces this output file.
% The original randperm_nulldistribution.mat is not overwritten.
output_file = 'randperm_nulldistribution_fixed.mat';
% Loaded directions remain fixed, exactly as in the previous script.
% If fitted from these same labels, direction fitting must be included in the
% null procedure before interpreting significance. Epoch shuffling also assumes
% labels can be exchanged individually within each participant.
null_method = 'Fixed directions; 3 DR / 3 NR label assignments within participant';
save(output_file,'permutedConsistency_allp_allchan', ...
    'permutedConsistency_allparticipants_allchan', ...
    'DC_all_perms_allchan','perm_idx','all_perms','sig_threshold_perchan', ...
    'feature_to_plot','channel_to_plot','channels','channel_names', ...
    'Operations_postfilter','feature_columns_original','check_constvalues', ...
    'nParticipants','nPerms','direction_matrix','subject_ID','dream_status', ...
    'null_method','-v7.3');
fprintf('Saved all feature distributions (lookup + draws) to %s\n',output_file);

%% Plot histograms per participant (selected channel AND feature)
DC_null_all = permutedConsistency_allp_allchan{channel_to_plot};
figure('Color','white');
for p = 1:length(nParticipants)
    subplot(ceil(length(nParticipants)/3),3,p);
    histogram(DC_null_all(p,:));
    title(sprintf('Participant %g, channel %g, feature %d', ...
        nParticipants(p),channels(channel_to_plot),feature_to_plot));
    xlabel('Direction Consistency');
    ylabel('Frequency');
end

%% Average across participants, and plot histogram
meanConsistency_permutedlables_allparticipants = mean(DC_null_all,1);
sig_threshold_95 = sig_threshold_perchan(channel_to_plot,feature_to_plot);
figure('Color','white');
histogram(meanConsistency_permutedlables_allparticipants,'HandleVisibility','off');
xlabel('Direction Consistency');
ylabel('Frequency');
xline(sig_threshold_95,'DisplayName','95th percentile');
legend('show');
title(sprintf('Null distribution: channel %g, feature %d', ...
    channels(channel_to_plot),feature_to_plot));

% The expanded variables above refer to feature_to_plot, not an average of
% features. Their rows/columns mean:
% permutedConsistency_allp_allchan{channel}: participant x permutation
% permutedConsistency_allparticipants_allchan: channel x permutation
% sig_threshold_perchan: channel x feature
% Other features: use view_permuted_consistency.m with the saved output file.
