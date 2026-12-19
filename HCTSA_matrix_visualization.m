%% HCTSA matrix visualization - feature values from 128Hz resampled and 0.75-30Hz bandpass filtered data

% Please see end of script for brief note on reduced no. of features (line 185).

clear;clc;

dataDir = 'C:\Users\User\Documents\DreamEEG HCTSA';
load(fullfile(dataDir,'Filtered_output_and_operations.mat'), ...
    'filtered_output','Operations_postfilter');

%% Prepare the heatmap only. Leave filtered_output and the MAT file unchanged.
assert(isreal(filtered_output) && height(Operations_postfilter)==size(filtered_output,2), ...
    'Expected real feature values and one Operations_postfilter row per feature.');
nInput = size(filtered_output,2);
hasInf = any(isinf(filtered_output),1);
hasNaN = any(isnan(filtered_output),1);
keep = ~(hasInf | hasNaN);
assert(nnz(keep)>=2,'Fewer than two finite features remain.');
fprintf('Input: %d features. Columns with Inf or -Inf: %d. Columns with NaN: %d.\n', ...
    nInput,nnz(hasInf),nnz(hasNaN));

% MATLAB must be able to locate the original hctsa normalization routine.
if isempty(which('BF_NormalizeMatrix'))
    [helperFile,helperFolder] = uigetfile('BF_NormalizeMatrix.m', ...
        'Select BF_NormalizeMatrix.m from your hctsa installation');
    assert(isequal(helperFile,'BF_NormalizeMatrix.m'), ...
        'Run the hctsa startup script or add the folder containing BF_NormalizeMatrix.m to the MATLAB path.');
    addpath(helperFolder);
end
fprintf('Normalizer: %s\n',which('BF_NormalizeMatrix'));
main_matrix = BF_NormalizeMatrix(filtered_output(:,keep),'mixedSigmoid');
assert(isequal(size(main_matrix),[size(filtered_output,1), nnz(keep)]), ...
    'Normalization changed the matrix dimensions. Check which BF_NormalizeMatrix is active.');

% Preserve the link to the original feature names and column numbers.
feature_columns_original = find(keep);
Operations_postfilter = Operations_postfilter(keep,:);
check_constvalues = find(std(main_matrix,0,1)==0 | any(~isfinite(main_matrix),1));
main_matrix(:,check_constvalues) = [];
Operations_postfilter(check_constvalues,:) = [];
feature_columns_original(check_constvalues) = [];
fprintf('After normalization and removal of constant or nonfinite features: %d.\n', ...
    size(main_matrix,2));

%% Variables List

% Prefer metadata beside the primary data. Print resolved paths for checking.
for name = {'channels_excluded.mat','Variable_list.mat','channel_names.mat'}
    metadataPath = fullfile(dataDir,name{1});
    if ~isfile(metadataPath)
        metadataPath = which(name{1});
    end
    assert(~isempty(metadataPath),'Cannot find %s. Check the primary dataset folder.',name{1});
    fprintf('Metadata: %s\n',metadataPath);
    load(metadataPath);
end

%% Sort by condition and electrode using the actual row labels
% The original plots require 19 retained electrodes and 27 cases per condition.
channel_list = channel_list(:);
dreamstate_list = dreamstate_list(:);
assert(numel(channel_list)==size(main_matrix,1) && ...
    numel(dreamstate_list)==size(main_matrix,1) && all(ismember(dreamstate_list,[0 1])), ...
    'Check that Variable_list.mat is from the primary dataset.');
assert(size(channel_names,1)==numel(channels),'Check the primary channel names.');
retained_rows = (1:numel(channels))';
retained_rows(channels_to_exclude) = [];
assert(numel(retained_rows)==19,'Expected 19 retained electrodes.');
df_rows = cell(19,1);
dl_rows = cell(19,1);
for ch = 1:19
    at_channel = channel_list == channels(retained_rows(ch));
    df_rows{ch} = find(at_channel & dreamstate_list==1);
    dl_rows{ch} = find(at_channel & dreamstate_list==0);
    assert(numel(df_rows{ch})==27 && numel(dl_rows{ch})==27, ...
        'Expected 27 DR and 27 NR cases at retained channel %d.',ch);
end
df_matrix_chansorted = main_matrix(vertcat(df_rows{:}),:);
dl_matrix_chansorted = main_matrix(vertcat(dl_rows{:}),:);
matrix_sortedfinal = [df_matrix_chansorted;dl_matrix_chansorted];

%% Compute correlation distance matrix
% Removing electrodes can leave some features constant, making Spearman
% correlation undefined. Exclude them before computing pairwise distances.
NaN_cols = find(all(matrix_sortedfinal == matrix_sortedfinal(1,:),1));
matrix_sortedfinal(:,NaN_cols) = [];
Operations_postfilter(NaN_cols,:) = [];
feature_columns_original(NaN_cols) = [];
assert(size(matrix_sortedfinal,2)>=2,'Fewer than two features remain for clustering.');
corr_dist = 1 - corr(matrix_sortedfinal,'type','Spearman');
assert(all(isfinite(corr_dist(:))),'Undefined Spearman distances remain.');
corr_dist(1:size(corr_dist,1)+1:end) = 0;
fprintf('Final heatmap: %d rows x %d features.\n',size(matrix_sortedfinal,1),size(matrix_sortedfinal,2));

%% Cluster tree

tree = linkage(squareform(corr_dist), 'average');
[h, T, order] = dendrogram(tree, 0);

% Row j in primary_operations identifies the feature at displayed column j.
primary_operations = Operations_postfilter(order(:),:);
plotted_columns_original = feature_columns_original(order(:));
assert(numel(plotted_columns_original)==height(primary_operations), ...
    'The plotted feature list is misaligned.');

%% HCTSA feature matrix final visualization - sorted by dream cond., chan, corr. clustering order

channel_names(channels_to_exclude,:) = [];

figure('Color','white');
imagesc(matrix_sortedfinal(:, order));
cb = colorbar();
ylabel(cb,"Feature Value");
ylabelHandle = ylabel("Time-Series Sorted by Channel and Dream Condition",'FontWeight','bold');
xlabel("Features sorted by Hier. Clustering");
yline(513.5,'Color','red','LineWidth',2.5);

% Combine the tick positions
ytick_positions = [1:27:513, 514:27:1026];

% Repeat the channel names for both halves
ytick_labels = repmat(channel_names(:,1), 2, 1);

% Set the combined tick positions and labels
set(gca, 'YTick', ytick_positions);
set(gca, 'YTickLabel', ytick_labels);

%set(gca,'YTick',(1:27:513));
%set(gca,'YTickLabel',channel_names(:,1));

% Adjust position of the ylabel
ylabelPosition = get(ylabelHandle, 'Position');
ylabelPosition(1) = ylabelPosition(1); % Move the y-label further to the left
set(ylabelHandle, 'Position', ylabelPosition);

%% HCTSA feature matrix final visualization - alternative y-axis labelling and order

ch_names_toReorder_idx = [1;2;3;4;5;6;17;7;8;9;10;18;11;12;13;14;19;15;16];
channel_names_reordered = channel_names(ch_names_toReorder_idx);

matrix_sortedfinal_df = matrix_sortedfinal(1:513,:);
matrix_sortedfinal_dl = matrix_sortedfinal(514:1026,:);

rows_perblock = 27; % 27 cases
blocks_df = mat2cell(matrix_sortedfinal_df, repmat(rows_perblock,19,1),size(matrix_sortedfinal_df,2));
blocks_dl = mat2cell(matrix_sortedfinal_dl, repmat(rows_perblock,19,1),size(matrix_sortedfinal_dl,2));

reordered_blocks_df = blocks_df(ch_names_toReorder_idx);
reordered_blocks_dl = blocks_dl(ch_names_toReorder_idx);

reordered_df_matrix = vertcat(reordered_blocks_df{:});
reordered_dl_matrix = vertcat(reordered_blocks_dl{:});

matrix_sortedfinal_newsort = [reordered_df_matrix;reordered_dl_matrix];

% Plot
figure('Color','white');
imagesc(matrix_sortedfinal_newsort(:, order));
cb = colorbar();
ylabel(cb,"Feature Value");
ylabelHandle = ylabel("Time-Series Sorted by Channel and Dream Condition",'FontWeight','bold');
xlabel("Features sorted by Hier. Clustering");
yline(513.5,'Color','red','LineWidth',2.5);

% Y-ticks
tick1_blocks = [1:6 7];     % Blocks 1-6 and 17 are now in positions 1-6 and 7
tick2_blocks = [8:11 12];   % Blocks 7-10 and 18 are now in positions 8-11 and 12 
tick3_blocks = [13:16 17];  % Blocks 11-14 and 19 are now in positions 13-16 and 17


% Compute tick centers for one half (top 513 rows)
tick1_start = (min(tick1_blocks)-1) * rows_perblock  + 1;
tick2_start = (min(tick2_blocks)-1) * rows_perblock + 1;
tick3_start = (min(tick3_blocks)-1) * rows_perblock + 1;

tick_half = [tick1_start; tick2_start; tick3_start];

ytick_positions = [tick_half; tick_half + 513];
ytick_labels = {'Frontal', 'Central', 'Occipital', 'Frontal', 'Central', 'Occipital'};

yticks(ytick_positions);
yticklabels(ytick_labels);
set(gca,'FontSize',12);

%% Brief note on reduced no. of features.

% STRICTLY for visualization purposes, there were three levels of additional filtering in this script: 

% Before normalization: Remove features containing Inf, -Inf or NaN.
% After normalization: Remove features that become constant or contain nonfinite values.
% At Spearman correlation:  Remove features that become constant after restricting the dataset to the 19 retained electrodes.