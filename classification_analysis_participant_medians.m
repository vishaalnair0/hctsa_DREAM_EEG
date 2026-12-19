%% Median Classification for All Channels All Features with 9 Cross-Validations - 128Hz FS, 0.75-30Hz Bandpass
clear;
clc;

dataFile = 'C:\Users\User\Documents\DreamEEG HCTSA\Filtered_output_and_operations.mat';
load(dataFile, 'filtered_output', 'Operations_postfilter');

main_matrix = filtered_output;

%% Dream Status, Channels and Participants

load('channels_excluded.mat');
load('Variable_list.mat');
load('channel_names.mat');


% AMENDED 1: keep the original participant loop (IDs 1 through 9).
% subject_ID and dream_status must follow the epoch order within each channel.
subject_ID = subject_ID(:);
dream_status = dream_status(:);
assert(isequal(unique(subject_ID),(1:9)'), ...
    'This Stage 1 script expects participant IDs 1 through 9.');
assert(length(nParticipants) == 9, ...
    'The original nParticipants variable must contain nine entries.');
assert(numel(subject_ID) == numel(dream_status) && ...
    all(ismember(dream_status,[0 1])), 'Check epoch labels: 1=DR, 0=NR.');
for participant = 1:length(nParticipants)
    assert(any(subject_ID == participant & dream_status == 1) && ...
           any(subject_ID == participant & dream_status == 0), ...
        'Each participant must have both DR and NR epochs.');
end

%% Stage 1 participant medians and leave-one-participant-out CV
% Store fold parameters separately so each fold can be checked after the run.
% Dimensions are channel x feature x held-out participant.
cv_threshold = nan(length(channels),size(main_matrix,2),9);
cv_direction = nan(size(cv_threshold));
for channel = 1:length(channels)
    channel_ID = find(channel_list == channels(channel));
    chandata = main_matrix(channel_ID,:);
    % Use signed infinities as ordered values in medians and comparisons.
    % Only the fitted decision boundary must be finite.
    assert(size(chandata,1) == numel(subject_ID) && ...
        isreal(chandata) && ~any(isnan(chandata(:))), ...
        'Check epoch count, complex values or NaNs at channel row %d.',channel);

    % One row per participant, one column per feature.
    % Compute each participant's medians independently, once per channel.
    participant_median_df = nan(9,size(chandata,2));
    participant_median_dl = nan(9,size(chandata,2));
    for participant = 1:9
        rows_df = subject_ID == participant & dream_status == 1;
        rows_dl = subject_ID == participant & dream_status == 0;
        participant_median_df(participant,:) = median(chandata(rows_df,:),1);
        participant_median_dl(participant,:) = median(chandata(rows_dl,:),1);
    end

    for feature = 1:size(chandata,2)
        for test_participant = 1:length(nParticipants)
            % AMENDED 3B - exclude the held-out participant from BOTH medians.
            training_participants = (1:9) ~= test_participant;
            median_dreamful = median(participant_median_df(training_participants,feature));
            median_dreamless = median(participant_median_dl(training_participants,feature));

            threshold = (median_dreamful + median_dreamless)/2;
            assert(isfinite(threshold), ...
                'Nonfinite threshold at channel row %d, feature %d, held-out participant %d.', ...
                channel,feature,test_participant);
            cv_threshold(channel,feature,test_participant) = threshold;
            cv_direction(channel,feature,test_participant) = ...
                2 * (median_dreamful > median_dreamless) - 1; % +1 or -1

            testrows = find(subject_ID == test_participant);
            testdata = chandata(testrows,feature);
            testrows_condition = dream_status(testrows);
            testrows_dreamful = find(testrows_condition);
            testrows_dreamless = find(~testrows_condition);
            testdata_dreamful = testdata(testrows_dreamful);
            testdata_dreamless = testdata(testrows_dreamless);
            testvalues = [testdata_dreamful;testdata_dreamless];
            test_labels = sort(testrows_condition,"descend");
            row_counter = 1;
            clear prediction_list;
            for i = 1:size(testvalues,1)
                test_value = testvalues(i);
                if median_dreamful > median_dreamless
                    % AMENDED 2: final direction is stored after CV.
                    if test_value >= threshold
                        prediction = 1;
                    else
                        prediction = 0;
                    end
                else
                    % AMENDED 2: final direction is stored after CV.
                    if test_value <= threshold
                        prediction = 1;
                    else
                        prediction = 0;
                    end
                end
                prediction_list{row_counter} = prediction;
                row_counter = row_counter + 1;
            end
            prediction_list = cell2mat(prediction_list);
            accurate = 0;
            for c = 1:size(prediction_list,2)
                if prediction_list(1,c) == test_labels(c,1)
                    accurate = accurate + 1;
                end
            end
            acc_percentage = (accurate/size(prediction_list,2))*100;
            acc_matrix(test_participant,:) = acc_percentage;
        end
        mean_accuracy = mean(acc_matrix,1);
        feature_accuracies(:,feature) = mean_accuracy;

        % AMENDED 3C - final fit AFTER CV, using all nine participant
        % medians in each condition. No fold parameters are reused here.
        all_median_dreamful = median(participant_median_df(:,feature));
        all_median_dreamless = median(participant_median_dl(:,feature));
        threshold_vector{channel,feature} = ...
            (all_median_dreamful + all_median_dreamless)/2;
        assert(isfinite(threshold_vector{channel,feature}), ...
            'Nonfinite final threshold at channel row %d, feature %d.',channel,feature);
        if all_median_dreamful > all_median_dreamless
            direction{channel,feature} = 1;
        else
            direction{channel,feature} = -1;
        end
        % Original tie convention retained: equal medians -> -1.
        % A value exactly on the threshold predicts DR in either direction.
        % End of final fit
    end
    chan_feat_accuracies(channel,:) = feature_accuracies;
end
threshold_matrix = cell2mat(threshold_vector);
direction_matrix = cell2mat(direction);

% AMENDED: preserve full channel names before later plot-only exclusions.
classifier_channel_names = channel_names;

% Re-run Stage 1 selection using these new CV accuracies. Any label-shuffle
% test that refits classifiers must also use participant-level medians.
% Keep the original results intact. The companion permutation script reads
% this new accuracy file from the same folder as the filtered input.
resultsDir = fileparts(dataFile);
save(fullfile(resultsDir,'classification_accuracies_Inf.mat'), ...
    'chan_feat_accuracies','Operations_postfilter','classifier_channel_names');
save(fullfile(resultsDir,'directions_and_thresholds_Inf.mat'), ...
    'direction_matrix','threshold_matrix','Operations_postfilter','classifier_channel_names');

%% Best Feature Accuracy for each channel

[m,idx] = max(chan_feat_accuracies,[],2);

chan_bestacc_withFeatureID = [m idx];

load('channel_names.mat');

%channel_names(channels_to_not_included,:) = [];


%% ------ STOP HERE if additional inspections of channel x features is not needed. The script hereafter is miscellaneous. ------ %%


%% Performance Distribution for each Channel

figure();
for s = 1:size(chan_feat_accuracies,1)
    data = chan_feat_accuracies(s,:);
    subplot(5,6,s)
    
    nbins = 0:2:100; % AMENDED: include 0% and 100%
    [N_norm,edges] = histcounts(data,nbins);
    plot (edges(1:end-1) , N_norm , 'b')
    hold on 
    xline(median(chan_feat_accuracies(s,:)),'Color','r','LineWidth',1.5)
    title([channel_names(s,1)]);
    %title(['Ch' num2str(k) ':' ' ' num2str(round(median(data),2))]);
end


%% Visualize the feature values of feature column Y (best-performing) at channel X for each case

channel_of_interest = 21; % change to channel of interest
featurecolumn_of_interest = 2726; % change to feature column of interest

onechannel_idx = find(channel_list == channels(channel_of_interest)); % AMENDED: row position -> original ID 

onechannel_featurevalues = main_matrix(onechannel_idx,featurecolumn_of_interest); 
df_idx_onechannel = find(dream_status);
dl_idx_onechannel = find(~dream_status);
onechannel_featurevalues_df = onechannel_featurevalues(df_idx_onechannel);
onechannel_featurevalues_dl = onechannel_featurevalues(dl_idx_onechannel);

figure('Color','White');
% AMENDED: case counts follow the data; line is the full-data fit, not a CV fold.
scatter(1:numel(onechannel_featurevalues_df),onechannel_featurevalues_df','DisplayName','Dreamful Condition','MarkerFaceColor','flat');
hold on
scatter(numel(onechannel_featurevalues_df)+(1:numel(onechannel_featurevalues_dl)),onechannel_featurevalues_dl','DisplayName','Dreamless Condition','MarkerFaceColor','flat');
yline(threshold_matrix(channel_of_interest,featurecolumn_of_interest),'r','DisplayName',"Full-data Threshold (descriptive)"); % change threshold matrix (rows,cols) as well
% AMENDED: title follows the selected feature and channel.
title(sprintf('Feature column %d at channel %s', ...
    featurecolumn_of_interest,string(classifier_channel_names(channel_of_interest,1))));
xlabel("Cases","FontWeight","bold");
ylabel("Feature Value","FontWeight","bold");
legend("Dreamful Condition","Dreamless Condition","Full-data Threshold (descriptive)");
set(gca,'FontSize',12);

%% Post-hoc analysis on spectral-power related features
% AMENDED: legacy exploratory block is disabled pending validation.
% Its fixed columns, 61.11 cutoff, across-channel averaging, and manual
% outlier exclusions still need validation for their intended use.
run_legacy_posthoc = false;
if run_legacy_posthoc 
 
SP_feat_accuracies = chan_feat_accuracies(:,3543:3898);

% Plot mean accuracy of SP features across channels
meanSP_acrosschan = mean(SP_feat_accuracies);

figure('Color','white');
histogram(meanSP_acrosschan,'HandleVisibility','off');
xline(61.11,'r');
xlabel('Distribution of Classification Accuracies for Spectral Power Features');
legend('Significance Threshold');

% How many SP features are greater than the 0.05 threshold?

sig_SP_features_idx = meanSP_acrosschan>= 61.11; % this is the 0.05 threshold value from 'Statistical_testing_accuracies.m' script
sig_SP_featurecolumns = find(sig_SP_features_idx); % Result is none by the way

% Visualize the distribution of spectral power performance at each channel for the main 19 electrodes

SP_feat_accuracies(channels_to_exclude,:) = [];
channel_names(channels_to_exclude,:) = [];

figure('Color','white');
for s = 1:size(SP_feat_accuracies,1)
    data = SP_feat_accuracies(s,:);
    subplot(5,4,s)
    
    histogram(data)
    hold on 
    xline(61.11,'Color','r','LineWidth',1.5)
    title(channel_names(s,1));
    xlabel('SP Features Classification Accuracies');
    hold off
end

% Are the features above the 0.05 threshold outliers? Check z-scores

for ch = 1:19
    acc_SP = SP_feat_accuracies(ch,:);
    z = (acc_SP - mean(acc_SP)) / std(acc_SP);

    outlier_perchannel{ch,:} = find(z > 2.5);
end


%% Additional SP-feature inspection; removing outliers

SP_feature_outliers = [53,76,175,179,292,296];

SP_feat_accuracies(:,SP_feature_outliers) = [];

figure('Color','white');
for s = 1:size(SP_feat_accuracies,1)
    data = SP_feat_accuracies(s,:);
    subplot(5,4,s)
    
    histogram(data)
    hold on 
    xline(61.11,'Color','r','LineWidth',1.5)
    title(channel_names(s,1));
    xlabel('SP Features Classification Accuracies');
    hold off
end

[m,idx] = max(SP_feat_accuracies,[],2);
SP_bestacc_withFeatureID = [m idx];

% Get the operations list

SP_Operations = Operations_postfilter(3543:3898,:);
SP_Operations(SP_feature_outliers,:) = [];

% Number of significant SP features per channel

for ch = 1:size(SP_feat_accuracies,1) % AMENDED: specify the row dimension
    significant_SPaccuracy_idx = SP_feat_accuracies(ch,:)>= 61.11;

    significant_SPfeaturecolumns = find(significant_SPaccuracy_idx);

    sig_SPfeatures_perchannel{ch,:} = significant_SPfeaturecolumns;
end


%% Visualize the feature values of feature column Y (best-performing) at channel X for each case

channel_of_interest = 17; % change to channel of interest
featurecolumn_of_interest = 3614; % change to feature column of interest

onechannel_idx = find(channel_list == channels(channel_of_interest)); % AMENDED: row position -> original ID 

onechannel_featurevalues = main_matrix(onechannel_idx,featurecolumn_of_interest); 
df_idx_onechannel = find(dream_status);
dl_idx_onechannel = find(~dream_status);
onechannel_featurevalues_df = onechannel_featurevalues(df_idx_onechannel);
onechannel_featurevalues_dl = onechannel_featurevalues(dl_idx_onechannel);

figure('Color','White');
% AMENDED: case counts follow the data; line is the full-data fit, not a CV fold.
scatter(1:numel(onechannel_featurevalues_df),onechannel_featurevalues_df','DisplayName','Dreamful Condition','MarkerFaceColor','flat');
hold on
scatter(numel(onechannel_featurevalues_df)+(1:numel(onechannel_featurevalues_dl)),onechannel_featurevalues_dl','DisplayName','Dreamless Condition','MarkerFaceColor','flat');
yline(threshold_matrix(channel_of_interest,featurecolumn_of_interest),'r','DisplayName',"Full-data Threshold (descriptive)"); % change threshold matrix (rows,cols) as well
title("Values for the Best-performing Spectral Power-related Feature at Channel O1");
xlabel("Cases","FontWeight","bold");
ylabel("Feature Value","FontWeight","bold");
legend("Dreamful Condition","Dreamless Condition","Full-data Threshold (descriptive)");
set(gca,'FontSize',12);



end % run_legacy_posthoc
