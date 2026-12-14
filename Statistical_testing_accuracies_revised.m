%% Statistical testing - Median Based Classifcation (EEG param.: 0.75-30Hz, 128Hz Fs)

clear;
clc;

addpath('D:\DREAMEEG_hctsa\plot_topography');
load('custom_locations.mat');

load("classification_accuracies.mat"); % saved from classification_analysis.m script

%% Variable list
load("channels_excluded.mat");
load("channel_names.mat");

channel_names(channels_to_exclude,:) = [];

%% Filter custom_locations 

ch_indexing = ismember(custom_locations.Number,channels_to_exclude);
check = find(ch_indexing);

custom_locations(check,:) = [];

%% Defining variables and dimensions

test_labels = [1 1 1 0 0 0];
prediction_list = nan(size(test_labels,2),1);
nParticipants = 1:9;
acc_matrix = nan(size(nParticipants,2),1);

% At this stage we omit the channels that are excluded in the registered report
chan_feat_accuracies(channels_to_exclude,:) = []; 

%% Loop and save predictions

for feature = 1:size(chan_feat_accuracies,2)
    for test_participant = 1: length(nParticipants)

    % Make predictions

        prediction_list = randsample(2,6,true)-1; % -1 because labels range from 0 to 1
            
            %% Accuracy check
            
            accurate = 0; 
            
            for c = 1:size(prediction_list,1)
                if prediction_list(c,1) == test_labels(1,c)
                    accurate = accurate + 1;
                end
            end
            acc_percentage = (accurate/size(prediction_list,1))*100;
        
            acc_matrix(test_participant) = acc_percentage;

    end
        mean_accuracy = mean(acc_matrix, 1);
        random_feature_accuracies(feature) = mean_accuracy;
end

%% Exact one-sided p-values for each feature at each channel
% AMENDED: the current null assumes 54 independent fair guesses.
% All nine participants must contribute six equally weighted test epochs.
% Use the original, unrounded LOOCV percentages from classification_accuracies.mat.
alpha = 0.05;
nTrials = numel(nParticipants) * numel(test_labels);
correct_raw = chan_feat_accuracies * nTrials / 100;
nCorrect = round(correct_raw);
valid = isfinite(chan_feat_accuracies);
assert(all(chan_feat_accuracies(valid) >= 0 & chan_feat_accuracies(valid) <= 100) && ...
       all(abs(correct_raw(valid) - nCorrect(valid)) < 1e-5), ...
       'Check raw accuracy percentages and the six-epochs-per-participant design.');

% Entry k+1 is P(X >= k), including predictions tied with the observed count.
probability_by_count = binopdf(0:nTrials,nTrials,0.5);
p_by_count = fliplr(cumsum(fliplr(probability_by_count)));
p_by_count(1) = 1;
sig_level = nan(size(chan_feat_accuracies));
sig_level(valid) = p_by_count(nCorrect(valid) + 1);
min_correct = find(p_by_count < alpha,1,'first') - 1;
sig_accuracy = 100 * min_correct / nTrials; % Minimum passing accuracy for plots
fprintf('Minimum passing score = %d/%d (%.6f%%), p = %.8f\n', ...
    min_correct,nTrials,sig_accuracy,p_by_count(min_correct+1));

%% Significant features per channel

row_counter = 1;
for i = 1:size(chan_feat_accuracies,1)
    % AMENDED: select by strict, uncorrected p < 0.05.
    [~,sig_features] = find(sig_level(i,:) < alpha);

    sig_features_perchannel{row_counter,1} = sig_features;
    sig_values_perchannel{row_counter,1} = sig_level(i,(sig_features));

    row_counter = row_counter +1;
end

%% No. of sig features per channel plot - visualization

sig_features_perchannel(:,2) = channel_names(:,2);
sig_features_ch = cell2mat(sig_features_perchannel(:,2));

[~, sortIdx] = ismember(custom_locations.Number, sig_features_ch);

sig_features_perchannel_reordered = sig_features_perchannel(sortIdx,:);

for z = 1:length(sig_features_perchannel)
    no_sig_ch = sig_features_perchannel_reordered{z};

    sig_count = numel(no_sig_ch);
    count_vector_forplot(1,z) = sig_count;
end

figure('Color','white');
scatter(1:length(count_vector_forplot),count_vector_forplot,'.');
hold on
plot(1:numel(count_vector_forplot),count_vector_forplot,'-','color','#D95319',HandleVisibility='off');
% AMENDED: the discrete test rejects about 3.795% of fair-guess results.
expected_count = sum(valid,2) * p_by_count(min_correct+1);
plot(1:numel(sortIdx),expected_count(sortIdx),'g-', ...
    'DisplayName','Expected count under random guessing');
xlabel('Channel','FontWeight','bold');
ylabel('N Sig. features','FontWeight','bold');
xticks(1:numel(count_vector_forplot));
xticklabels(custom_locations.labels);
legend("No. of significant features", "Expected count under random guessing");
title("No. of significant features at each channel");
hold off

%% Topo plot for no. of significant feautures at each channel

ch_list = custom_locations{:,2};

%count_vector_forplot = count_vector_forplot(:,custom_locations.Number);

figure('Color','white');
[fig,ch_x,ch_y] = plot_topography_nosmooth(ch_list,count_vector_forplot,true,custom_locations,false,true,1000);
hold on
scatter(ch_x,ch_y,150,count_vector_forplot,"filled");
title("No. of significant features at each channel");
hold off

%% Random Distribution and Performance Distribution Visualization for each channel

figure('Color','white');
for k = 1:size(chan_feat_accuracies,1)
    data = chan_feat_accuracies(k,:);
    subplot(5,4,k)
    
    % AMENDED 5: center both distributions on attainable accuracies.
    nbins = (-0.5:1:nTrials+0.5) * (100/nTrials);
    [N_norm,edges] = histcounts(data,nbins);
    plot((0:nTrials)*(100/nTrials),N_norm,'b')
    hold on 
    %xline(median(chan_feat_accuracies(k,:)),'Color','r','LineWidth',1.0)
    %title(['Ch' num2str(k) ':' ' ' num2str(round(median(data),2))]);
    xline(sig_accuracy,'Color','r','LineWidth',1.0);
    title([channel_names(k,1)]);

    hold on
    histogram(random_feature_accuracies, nbins, 'DisplayStyle', 'stairs','EdgeColor',[0.4660 0.6740 0.1880],'LineWidth',1.0);
    hold off
end
