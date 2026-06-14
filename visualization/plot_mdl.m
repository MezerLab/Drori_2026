function [h, h_scatter,h_text, h_mdl] = plot_mdl(mdl,varargin)
% set add_text to true to add the model's R squared and p value

[found, MarkerSize, varargin] = argParse(varargin,'MarkerSize');
if ~found; MarkerSize = 20; end

[found, DataColor, varargin] = argParse(varargin,'Color');
if ~found; DataColor = [80, 114, 123]/255; end
% if ~found; DataColor = [215, 75, 14]/255; end

[found, bounded_line, varargin] = argParse(varargin,'BoundedLine');
if ~found; bounded_line = true; end

[found, ZeroCenter, varargin] = argParse(varargin,'ZeroCenter');
if ~found; ZeroCenter = false; end

[found, y_lim, varargin] = argParse(varargin,'ylim');
[found, x_lim, varargin] = argParse(varargin,'xlim');


% other color [69, 123, 157]/255


% If there is one x: plot x vs. y
% Else, if there are multiple x (multiple regression): plot the model (y
% predicted vs. y)

if length(mdl.PredictorNames) > 1
    t0 = array2table([mdl.Fitted, mdl.Variables{:,mdl.ResponseName}],...
        "VariableNames",{'x',mdl.ResponseName});
    mdl0 = fitlm(t0,sprintf('%s~x',mdl.ResponseName));
    h = plot(mdl0);
else
    h = plot(mdl);
end

ax = gca;

[found, YLabel, varargin] = argParse(varargin,'YLabel');
if found
    ax.YLabel.String = YLabel;
end
[found, XLabel, varargin] = argParse(varargin,'XLabel');
if found
    ax.XLabel.String = XLabel;
end

axis square
grid on

% replace plot data by scatter
h(1).Visible = 'off';
hold on
h1 = scatter(h(1).XData,h(1).YData,[],DataColor);
h1.MarkerFaceColor = h1.MarkerEdgeColor;
h1.MarkerFaceAlpha = .7;
h1.SizeData = MarkerSize;

h_scatter = h1;

% Lines properties
for j=2:numel(h)
    h(j).Color = [.1 .1 .1]*5;
    h(j).LineWidth = 1.5;
end

h_mdl = [];
if bounded_line
    if isempty(which('boundedline'))
        warning("boundedline.m not in MATLAB's path. It can be downloaded from: https://www.mathworks.com/matlabcentral/fileexchange/27485-boundedline-m");
    else
        x = h(2).XData;
        y = h(2).YData;
        err = abs(h(3).YData(1:length(y)) - y);
        h_mdl = h;
        h = boundedline(x,y,err,...
            'alpha','cmap',[.1 .1 .1]*5,'transparency',0.3);
    end
end

% Pad axis
ax.XLim = minmax(h1.XData) + [-1,1]*diff(ax.XLim)/7;
ax.YLim = minmax(h1.YData) + [-1,1]*diff(ax.YLim)/7;


% Overwrite axes lims with user's input 
if ~isempty(x_lim)
    ax.XLim = x_lim;
end
if ~isempty(y_lim)
    ax.YLim = y_lim;
end

% Overwrite axes lims with symmetric lims around zero 
if ZeroCenter
    ax.XLim = [-max(abs(ax.XLim)), max(abs(ax.XLim))];
    ax.YLim = [-max(abs(ax.YLim)), max(abs(ax.YLim))];
end

lgd = legend;
lgd.Visible = 'off';

h_text = [];

if length(mdl.PredictorNames) > 1
    ax.XLabel.String = '$\hat{y} = f(x)$';
    ax.XLabel.Interpreter = 'latex';

    hr=refline(1,0);
    hr.Color= 'k';
    hr.LineStyle = '--';
end

