function [posthoc_positions,Text,coef, signif] = lme_posthoc(lme,ALPHA,EffectName)


% T             input table to fitlme
%
% lme           output model of fitlme
%
% EffectName    A 2-level Fixed Effect

% FITLME POST-HOC TESTS
% This function localizes mrGrad's Position:Group interaction to specific
% positions.
% In case Position:Group Effect is significant, we will find the
% positions that drive the difference between the groups. For that, we will
% find positions in which the group-difference are significantly different
% from the reference level. By default, the reference level is the first
% level (Position=1). However, we want to choose the reference level such
% that it is the position where there's minimal difference between the
% groups, and ask which positions significantly differ from it, in the
% direction of the original interaction effect.
% % For that, we sort positions by ascending Group difference (give them
% pseudo labels), then we convert the Position variable into a categorical
% variable, and re-compute the LMM model. We then find levels where the
% Position_x:Group is significant (that is, significantly different from
% Position_REFERENCE:Group), with a constraint that only significance in
% the direction of the original interaction counts (Namely, if the real
% beta has s sign (-/+), post hoc analysis should not mark opposite effects
% as significant since they actually reduce the overall effect). Then, we
% give these position back their real labels.

T = lme.Variables; % variables table
level_names = unique(cellstr(T.(EffectName))); % Group fixed-effect levels
if numel(level_names)~=2
    error('GROUP effect should have 2 levels (%d provided)',numel(level_names));
end


if ~exist('ALPHA','var') || isempty(ALPHA)
    ALPHA = .05;
end

EffectName = string(EffectName);
if isempty(EffectName)
    error('Please provide a GROUP effect name (e.g., ''ResearchGroup'')');
end

% Find the Position:GROUP interaction name
all_effects = lme.Coefficients.Name(2:end);
EffectInteractionIdx = contains(all_effects,EffectName) ...
    & contains(all_effects,'Position') ...
    & count(all_effects, ":") == 1; % only first-order (two-way) interaction
EffectInteraction = all_effects{EffectInteractionIdx};

% Calculate the Difference between the two levels of EffectName, in each of
% the Positions, then find the minimum difference to be the reference level
orig_positions = unique(T.Position, 'stable')';
nodes = 1:length(orig_positions);

Diff = nan(size(orig_positions));
for jj = 1:length(orig_positions)
    pos = orig_positions(jj);
    tmp = T(T.Position==pos,:);
    Means = cellfun(@(x) mean(tmp.Response(tmp.(EffectName)==x)),level_names);
    Diff(jj) = Means(1)-Means(2);
end
Diff = abs(Diff);
[~,level_reorder] = sort(Diff,'ascend');

lookup_tbl = table;
lookup_tbl.pseudo_node = nodes(:); % 1:NPositions
lookup_tbl.true_position = orig_positions(level_reorder)'; % reorder true positions
lookup_tbl.true_node = nodes(level_reorder)';% reorder true nodes

T.Position_orig = T.Position; % keep the real position levels aside

% convert true position to new order position (categorical)
Pseudo_position = arrayfun(@(t) lookup_tbl.pseudo_node(lookup_tbl.true_position==t),T.Position); % we replace position levels by a temporary label

T.Position = categorical(Pseudo_position); % Now 'Position' contains pseudo positions for the post hoc modelling

% Post Hoc Model 
% (categorical Position, reordered by acsending GROUP difference)
formula = sprintf('%s',lme.Formula);
formula = strrep(formula,'^2',''); % remove second order terms
lme_categorical_pos = fitlme(T,formula);

coef = lme_categorical_pos.Coefficients;
coef = dataset2table(coef);

% -------------------------------------------------------------------------
% Keep only Position:GROUP effects
interaction_terms = strsplit(EffectInteraction,":");
idx = cellfun(@(a) all(cellfun(@(b) contains(a,b), interaction_terms)), coef.Name) ...
    & count(coef.Name, ":") == count(EffectInteraction, ":");
coef = coef(idx,:);

% -------------------------------------------------------------------------
% Sign of original Position:GROUP interaction
interactionSign = sign(lme.Coefficients.Estimate(lme.Coefficients.Name==...
    strjoin(string(interaction_terms),":")));

% -------------------------------------------------------------------------
% RE-estimate one-tailed p-value (sign of original interaction)
% Although the categorical model tests position effect in ANY direction, we
% really use it as a post hoc test for hypothesizing change in one
% direction - the direction of the original model's interaction. Therefore,
% we do not treat change in the opposite direction as significant, since it
% does not contribute to the overall estimate but rather diminishes it.
% We will re-calculate one-tailed t-stats and p-values. 

for jj = 1:height(coef)
    coefname = coef.Name{jj};
    % build contrast vector of correct length
    C = zeros(1, length(lme_categorical_pos.CoefficientNames));
    C(lme_categorical_pos.CoefficientNames==string(coefname)) = 1;
    % F test for the contrast
    [~, F, df1, df2] = coefTest(lme_categorical_pos, C);
    % estimate of that coefficient
    estimate = coef.Estimate(jj);
    % signed t value
    tstat = sign(estimate) * sqrt(F);

    % one-sided:
    if interactionSign > 0
        p_one = 1 - tcdf(tstat, df2); % test estimate > 0
    else
        p_one = tcdf(tstat, df2);     % test coefficient < 0
    end

    coef.tStat(jj) = tstat;
    coef.pValue(jj) = p_one;
end

% correct p-values
% q = 0.08;
% coef.p_FDR = mafdr(coef.pValue, "BHFDR", true);

% Mark significance
% coef.H1 = coef.pValue < ALPHA;

coef.H1 = coef.pValue < ALPHA ...
    & sign(coef.Estimate)==interactionSign;

% coef.H1 = coef.p_FDR < q ...
%     & sign(coef.Estimate)==interactionSign;

% -------------------------------------------------------------------------
% Convert pseudo nodes back to true positions
coef.Properties.VariableNames{'Name'} = 'PseudoName'; % names were given based on the pseudo nodes
coef.("Name") = cell(height(coef),1); coef = movevars(coef, "Name", "Before", "PseudoName");
coef.("TrueNode") = nan(height(coef),1); coef = movevars(coef, "TrueNode", "Before", "PseudoName");
coef.("TruePosition") = nan(height(coef),1); coef = movevars(coef, "TruePosition", "Before", "PseudoName");

for jj = 1:height(coef)
    idx_lut = arrayfun(@(ps_num) contains(coef.PseudoName{jj},ps_num),...
        "Position_"+lookup_tbl.pseudo_node); % index corresponding to lookup_tbl
    idx_lut = find(idx_lut,1,"last");
    if ~isempty(idx_lut)
        pseudo_node = lookup_tbl.pseudo_node(idx_lut);
        true_node = lookup_tbl.true_node(idx_lut);
        true_position = lookup_tbl.true_position(idx_lut);

        coef.Name{jj} = strrep(coef.PseudoName{jj},...
            num2str(pseudo_node), num2str(true_node));
        coef.TruePosition(jj) = true_position;
        coef.TrueNode(jj) = true_node;
    else
        coef.Name{jj} = coef.PseudoName{jj};
    end
end



% Add reference node (not currently in the table)
% Actually, it should always be the first row in lookup_tbl
RefIdx_lut = ~ismember(lookup_tbl.true_node, coef.TrueNode); % = 1
jj = height(coef) + 1;
coef.TrueNode(jj) = lookup_tbl.true_node(RefIdx_lut);
coef.TruePosition(jj) = lookup_tbl.true_position(RefIdx_lut);
coef.pValue(jj) = 1;
coef.DF(jj) = coef.DF(1);
coef.PseudoName{jj} = 'REFERENCE_POSITION';
coef.Name{jj} = regexprep(coef.Name{1}, ...
    "Position_"+coef.TrueNode(1), "Position_"+coef.TrueNode(jj));

% -------------------------------------------------------------------------
% sort by true position
coef = sortrows(coef,"TrueNode");


% % -------------------------------------------------------------------------
% % Correction for multiple dependent comparisons  (based on Nichols and Holmes)
% nPerm = 200;
% 
% % observed t statistics (no permutation)
% [~,~,stats_obs] = fixedEffects(lme_categorical_pos,'DFMethod','satterthwaite');
% t_obs = stats_obs.tStat(idx);
% t_thresh = tinv(0.95, stats_obs.DF(end));   % ~p<.10 one-sided
% 
% % signed t (for chosen direction)
% t_dir = interactionSign * t_obs;
% 
% % thresholded vector
% is_sig = t_dir > t_thresh;
% 
% % threshold for forming clusters (uncorrected, liberal)
% t_thresh = tinv(0.95, stats_obs.DF(1));   % ~p<.10 one-sided
% 
% % find clusters of adjacent positions
% clusters = bwconncomp(is_sig);
% nClust = clusters.NumObjects;
% 
% % compute observed cluster masses
% obs_cluster_mass = zeros(nClust,1);
% for c = 1:nClust
%     inds = clusters.PixelIdxList{c};
%     obs_cluster_mass(c) = sum(t_dir(inds));   % cluster mass
% end
% 
% % ------------------ permutation null ------------------
% max_cluster_mass = zeros(nPerm,1);
% 
% for perm = 1:nPerm
% 
%     % permute group labels
%     tbl_perm = T;
%     tbl_perm.(EffectName) = T.(EffectName)(randperm(height(T)));
% 
%     % refit model
%     lme_perm = fitlme(tbl_perm, formula);
% 
%     % t stats in permutation
%     [~,~,stats_perm] = fixedEffects(lme_perm,'DFMethod','satterthwaite');
%     t_perm = stats_perm.tStat(idx);
% 
%     % signed
%     t_perm_dir = interactionSign * t_perm;
% 
%     % threshold
%     perm_sig = t_perm_dir > t_thresh;
% 
%     % clusters in permutation
%     clusters_perm = bwconncomp(perm_sig);
% 
%     if clusters_perm.NumObjects == 0
%         max_cluster_mass(perm) = 0;
%     else
%         % compute mass for each permuted cluster and keep maximum
%         masses = zeros(clusters_perm.NumObjects,1);
%         for c = 1:clusters_perm.NumObjects
%             inds = clusters_perm.PixelIdxList{c};
%             masses(c) = sum(t_perm_dir(inds));
%         end
%         max_cluster_mass(perm) = max(masses);
%     end
% end
% 
% 
% % ------------------ corrected p-values ------------------
% p_corr_cluster = zeros(nClust,1);
% for c = 1:nClust
%     p_corr_cluster(c) = mean(max_cluster_mass >= obs_cluster_mass(c));
% end


% -------------------------------------------------------------------------
% Significance:
% From the 'significant' levels, take only the real post-hoc
% significant (only those in the sign of the original interaction,
% which really contribute to the interaction, and not those with
% opposite sign, which diminishes it)
% % post-hoc significance index
% coef.posthoc_signif = coef.pValue < ALPHA ...
%     & sign(coef.Estimate)==interactionSign;

% % p-value corrected
% p_corr = mafdr(coef.pValue,'BHFDR', true)

% legacy outputs for compatibility of older code
posthoc_positions = coef.TruePosition(coef.H1);
posthoc_nodes = coef.TrueNode(coef.H1);
signif = coef.H1;

% Display results as text
if ~isempty(posthoc_nodes)
    num_str = array_to_range(posthoc_nodes);
    Text=sprintf('post-hoc analysis: Positions with %s differences: #%s',EffectName,num_str);
    disp(Text);
else
    Text=sprintf('post-hoc analysis found no specific position that shows %s difference',EffectName);
    disp(Text);
end