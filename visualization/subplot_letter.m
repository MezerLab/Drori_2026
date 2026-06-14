function [annot,ax,str] = subplot_letter(ax,sbplt_num,x_pos,y_pos,varargin)

SubplotLetters = 'A':'Z';
Units = ax.Units;
ax.Units = "normalized"; pause(.1);
if ~exist('tx','var') || isempty(x_pos)
    x_pos = min(max(ax.OuterPosition(1),0),1);
end
if ~exist('ty','var') || isempty(y_pos)
    y_pos = sum(ax.Position([2,4]));
    y_pos = min(max(y_pos,0),.98);
end

str=SubplotLetters(sbplt_num);

indvarg = strcmpi('lower',varargin);
if any(indvarg)
    str = lower(str);
    varargin(indvarg) = [];
end
indvarg = strcmpi('()',varargin);
if any(indvarg)
    str = sprintf('(%s)',str);
    varargin(indvarg) = [];
end

annot=annotation(ancestor(ax, 'figure'),'textbox',[x_pos,y_pos,.1,.1],varargin{:},...
    String=str,BackgroundColor='none',...
    EdgeColor='none',VerticalAlignment='bottom');

ax.Units = Units;