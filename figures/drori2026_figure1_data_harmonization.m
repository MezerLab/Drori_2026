function drori2026_figure1_data_harmonization(Export)
% drori2026_data_harmonization

% Figure 1: Normalization (fig1 for within, fig2 for between) - one axes for all images
% open /ems/elsc-labs/mezer-a/code/elior/Projects/PPMI_dataset/analysis/harmonization_qc/image_harmonization_main.m

Export = exist("Export", "var") && ~isempty(Export) && Export;

cfg = drori2026_config();
outdir = fullfile(cfg.outdir,'display_items/Figures');

fignum = 1;

Meta = readtable(cfg.dataset.meta);
histdir = fullfile(cfg.outdir,'analysis_output/image_histograms');

im_base = ["t1","t2","pd"];
im_base_disp = ["T1w","T2w","PDw"];
im_name = [im_base + "_uncorrected", im_base];
im_name_disp = [im_base_disp + " (raw)", im_base_disp + " (corrected)"];
histogram_files = fullfile(histdir, compose("histograms_%s.csv",im_name));

% -------------------------------------------------------------------------
% Generate histograms if not exist
if any(arrayfun(@(f) ~exist(f,"file"), histogram_files))
    build_image_histograms(0);
end

% -------------------------------------------------------------------------
% Load histograms
Histograms = struct;
for jj = 1:length(histogram_files)

%     Histograms.(im_name(jj)) = readtable(histogram_files(jj),...
%         ReadRowNames=1,ReadVariableNames=1);

    h = readmatrix(histogram_files(jj)); % X2 faster than readtable

    Histograms.(im_name(jj)).vals = h(2:end,2:end);
    Histograms.(im_name(jj)).x = h(1,2:end);

end

% -------------------------------------------------------------------------

FontSize = 16;
cmap = [
     3   52   89
    33  113  181
    78  179  211
   166  219  240
] / 255;

% WITHIN SINGLE SUBJECT / BETWEEN SUBJECTS
% fig_ttl = ["Within Subject (example)", "between HC subjects (Baseline)"];
for single_subject = [true, false]

    fignum_tmp = abs(single_subject-1)+1;

    histograms = cellfun(@(f) Histograms.(f).vals, fieldnames(Histograms),'un',0);
    xvals = cellfun(@(f) Histograms.(f).x, fieldnames(Histograms),'un',0);
    meta = Meta;

    if single_subject
        SubjectID = 3105;
        idx_sub = meta.SubjectID==SubjectID;

        visit_names = {'Baseline','Month 12','Month 24','Month 48'};
        idx_rm = ~ismember(meta.Visit,visit_names) ...
            | isempty(meta.AnalysisDir);

        idx = idx_sub & ~idx_rm;
    else
        visit_names = "Baseline";
        %     visit_names = {'Baseline','Month 12','Month 24','Month 48'};
        idx_rm = ~ismember(meta.Visit,visit_names) ...
            | isempty(meta.AnalysisDir);

        idx_rm = idx_rm | meta.ResearchGroup ~="Control";

        idx = ~idx_rm;
    end

    meta = meta(idx,:);
    histograms = cellfun(@(h) h(idx,:),histograms,'un',0);

    % FIGURE
    % cls;
    fig=figure(WindowState="maximized", Color="w");

    add_axes = (length(im_base) < 4) * (4-length(im_base));

    nRows = 2;
    realCols = length(im_base);
    nCols = realCols + add_axes;
%     [rows,cols] = optimize_subplot_grid(length(histograms));
    tld = tiledlayout(fig, nRows, nCols, TileSpacing="loose", Padding="loose");

    k = 0; % tile number
    for jj = 1:length(histograms)

        k = k + 1;
        if mod(jj-1, realCols)==0
            k = k + add_axes;
        else
        end
        vals = histograms{jj};

        idx_isnan = any(isnan(vals),2);
        vals(idx_isnan,:) = [];

        % normalize peak to 1
        vals = vals./max(vals,[],2);

        % since the gaussian smoothing sometimes introduces fake rising tails to
        % the histograms, we will remove them to aviod Dice miscalsulation and
        % false visualization. We'll find the 'real' minimum before and after
        % the peak and minimize all values before and after them (unless they
        % are zero)
        for rr = 1:size(vals,1)

            A = vals(rr,:);
            nonZeroIdx = find(A ~= 0);   % indices of non-zero elements
            A_valid = A(nonZeroIdx(1):nonZeroIdx(end)); % remove zero padding
            offset = nonZeroIdx(1) - 1;  % store offset for original indexing
            [~, peakRelIdx] = max(A_valid); % Find Peak Index

            % Find Real Minimum Before Peak
            [minBeforeVal, minBeforeRelIdx] = min(A_valid(1:peakRelIdx)); % Find Minimum Before Peak
            minBeforeIdx = minBeforeRelIdx + offset;   % convert to original index
            % Replace values before minimum index (except zeros)
            for i = 1:minBeforeRelIdx-1
                A(i) = min([minBeforeVal, A(i)]);
            end

            % Find Real Minimum After Peak
            [minAfterVal, minAfterRelIdx] = min(A_valid(peakRelIdx:end)); % Find Minimum After Peak
            minAfterIdx = (peakRelIdx - 1) + minAfterRelIdx + offset;   % convert to original index
            % Replace values before minimum index (except zeros)
            for i = minAfterIdx+1:length(A)
                A(i) = min([minAfterVal, A(i)]);
            end
            vals(rr,:) = A;
        end

        % -----------------------------------------------------------------
        % compute dice
        % -----------------------------------------------------------------
        n = size(vals, 1);                           % Number of histograms
        intersection = min(vals,[],1);               % Elementwise minimum across all histograms
        union = sum(vals,1,"omitnan");               % Elementwise sum of all histograms
    
        dice = n * sum(intersection) ./ sum(union);  % Dice-like formula
        overlap = intersection;                      % This is the shared overlap between all histograms
        % -----------------------------------------------------------------

        % alternatively, compute mean dice from mean histogram
        %     dice = mean_intersection_dice(vals);
        %     intersection_y = min(vals);
        %     overlap = intersection_y;
        % -----------------------------------------------------------------

        x = xvals{jj};
        y = vals;

        % remove empty bins
        union_y = sum(vals,"omitnan");
        idx = union_y < 0.001;
        x(idx) = [];
        y(:,idx) = [];
        overlap(idx) = [];


        ax = nexttile(tld, k);
        hold on

        h2 = area(x,overlap,'EdgeColor','none','FaceColor',[242, 204, 143]/255,'FaceAlpha',.4);

        if single_subject
            h = plot(x,y,'LineWidth',1);
            arrayfun(@(i) set(h(i), 'Color', cmap(i,:)), 1:length(h));
            lgd_handles = [h;h2];
            lgd_entries = [visit_names,'overlap'];
        else
            h1 = plot(x,y,'LineWidth',.5,'Color',[ 70 130 180] / 255);
            hold on
            h3=plot(x,mean(y,"omitnan"),'LineWidth',1,'Color',[230, 57, 70]/255);
            lgd_handles = [h1(1);h3;h2];
            lgd_entries = {'Single subjects','Mean histogram','overlap'};

            if im_name(jj)=="pd"
                xlim([0 3]);
            end
        end

        axis square
        grid on
        box on

        switch im_name(jj)
            case "t1"
                ax.XLim = [0, 1.5];
            case "t2"
                ax.XLim = [0, 5];
            case "pd"
                ax.XLim = [0, 2];
        end

        % X LABEL
        x_lbl = im_name_disp(jj);
        xlabel(x_lbl);

        % Y LABEL
        if mod(jj-1,realCols)==0 % first subplot in each row
            %         y_lbl = ["Raw Data", "Corrected Data"];
            %         ylabel(["Relative Frequency",y_lbl(1 + (jj-1)/cols)]);
            ylabel("Relative Frequency");
        end
        ax.FontSize = FontSize;

        % LEGEND & Panel Letter
        if jj==1
            pause(.5)
            lgd = legend(lgd_handles,lgd_entries,FontSize=FontSize*0.8);
            drawnow
            lgd.Position(1) = lgd.Position(1)+0.05;
            lett = subplot_letter(ax, fignum_tmp,[],[],FontSize=24, FontWeight='bold');
        end

        % DICE TEXTBOX
        txt = sprintf('Dice = %.2f',dice);
        pause(1);
        pos = ax.Position;
        Text.x = pos(1) + 0.02;
        Text.y =  pos(2) + 0.02;
        Text.w =  0.1504;
        Text.h =  0.0518;

        h=annotation("textbox",[Text.x,Text.y,Text.w,Text.h],String=txt,...
            FontSize=FontSize,BackgroundColor=[1,1,1],FitBoxToText="on",...
            HorizontalAlignment="center", FaceAlpha=0.5);
        
    end

    % ADD PSEUDO AXES IN THE BACKGROUND
    ax = findall(tld, 'Type', 'axes');
    ax = flipud(ax);   % ensures tile order: 1,2,3,...

    bgAx = gobjects(nRows,1);

    for r = 1:nRows
        % Indices of tiles in this row
        idx = (r-1)*realCols + (1:realCols);
    
        axFirst = ax(idx(1));
        axLast  = ax(idx(end));
    
        % Compute bounding box spanning full row
        pos1 = axFirst.Position;
        posN = axLast.Position;
    
        bgPos = [
            pos1(1), ...
            pos1(2), ...
            posN(1) + posN(3) - pos1(1), ...
            pos1(4)
        ];
    
        % Create background axes
        bgAx(r) = axes(fig, ...
            'Position', bgPos, ...
            'XTick', [], ...
            'YTick', axFirst.YTick, ...
            'YLim', axFirst.YLim,...
            'FontSize',FontSize);
        grid on
        % Push to background
        uistack(bgAx(r), 'bottom');

        arrayfun(@(a) set(a,'Box','off'),ax(idx));
        arrayfun(@(a) set(a.YAxis,'Visible','off'),ax(idx(2:end)));

        % add row title
        ttl_clr = [1, 1 ,1] *0.5;
        hLine = line(bgAx(r), bgAx(r).XLim + [1, -1]*0.2, [1 1]*bgAx(r).YLim(2) + 0.1, ...
        'LineWidth',1.2, 'Color',ttl_clr, 'Clipping','off');

        ttl = ["Before Correction", "After Correction"];
        ttl = ttl(r);
        hText = text(bgAx(r),mean(bgAx(r).XLim), bgAx(r).YLim(2) + 0.1, ['  ', ttl, '  '], ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','middle', ...
            'BackgroundColor','w', ...
            'Color',ttl_clr, ... 
            'FontWeight','bold', ...
            'FontSize',FontSize);

    end

    % add a vertical 'title' for the entire fig
    axRef = nexttile(tld, 1 + add_axes); 
    axPos = axRef.Position;
    x = axPos(1) - 0.07;

    % Vertical line spanning all rows
    xLine = axPos(1) - 0.07;   % left of column 2
    yLine = [0.2 0.8];        % full figure height
    annotation(fig,'line', ...
        [xLine xLine], yLine, ...
        'LineWidth',1.5, 'Color',ttl_clr);

    % Vertical title text
    ttl = ["Within-subject Correction", "Between-subjects Correction"];
    ttl = ttl(fignum_tmp);

    xMid = xLine;
    yMid = mean(yLine);

    hTxt=annotation(fig,'textbox', ...
        [x, 0.5, 0.1 0.1], ...
        'String',ttl, ...
        'Rotation',90, ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','middle', ...
        'LineStyle','none', ...
        'BackgroundColor','w', ...
        'FontWeight','bold', ...
        'FontSize',FontSize, ...
        'Color',ttl_clr, ...
        'FitBoxToText', 'on');

%     drawnow   % REQUIRED for Extent to be valid
    % Resize box to exact text size
%     hTxt.Position(3:4) = hTxt.Extent(3:4);
    
    % Center textbox EXACTLY on line midpoint
    pause(.5);
    hTxt.Position(1) = xMid + hTxt.Position(4)/3;
    hTxt.Position(2) = yMid - hTxt.Position(3)/1.2;

    % Move panel letter position to fit vertical line
    lett.Position(1) = xLine;

    % mark small figure borders
    lines = {[.5 .51], [0 0];...
        [.5 .51], [1 1]};
    annotation(fig,'line',lines{1,1}, lines{1,2});
    annotation(fig,'line',lines{2,1}, lines{2,2});
    lines = flip(lines,2);
    annotation(fig,'line',lines{1,1}, lines{1,2});
    annotation(fig,'line',lines{2,1}, lines{2,2});

    % EXPORT FIGURES
    if single_subject
        str1 = "within_subject_" + SubjectID;
    else
        str1 = "between_subjects_" + visit_names;
        if length(unique(meta.ResearchGroup))==1
            str1 = str1 + "_" + meta.ResearchGroup{1};
        end
    end
    if ~exist('tmp_files', 'var')
        tmp_files = cell(1,2);
    end
    file_name = [tempname(tempdir), '.png'];
    tmp_files{fignum_tmp} = file_name;
    exportgraphics(fig,file_name,Resolution=cfg.dpi,BackgroundColor="w");
    close(fig);

end

im1 = imread(tmp_files{1});
im2 = imread(tmp_files{2});

b = 150;
im1([1:b, end-b:end],:,:) = [];
im2([1:b, end-b:end],:,:) = [];

im1(:,[1:1100, end-b:end],:) = [];
im2(:,[1:1100, end-b:end],:) = [];

im = [im1; im2];

% remove all padding from final image
isWhite = all(im == 255, 3);   % r × c logical matrix
nonWhiteRows = any(~isWhite, 2);   % r × 1
rowStart = find(nonWhiteRows, 1, 'first');
rowEnd   = find(nonWhiteRows, 1, 'last');
nonWhiteCols = any(~isWhite, 1);   % 1 × c
colStart = find(nonWhiteCols, 1, 'first');
colEnd   = find(nonWhiteCols, 1, 'last');
im = im(rowStart:rowEnd, colStart:colEnd, :);

% imshow(im);
if Export
    if ~exist(outdir, "dir")
        mkdir(outdir);
    end
    file_name = fullfile(outdir,sprintf('Figure%d_normalization.png',fignum));
    imwrite(im,file_name);
    
    fprintf("Figure %d saved in: %s\n", fignum, file_name);
else
    fig = figure;
    imshow(im);
end
