function outFig = brain_rendering(Cortex_mask_path, additional_masks_paths,additional_masks_color,outFig)

ctx_color = [.1 .1 .1]*9.5;
if ~exist('additional_masks_color','var')
    additional_masks_color = ctx_color;
end
if size(additional_masks_color,1)==1
    repmat(additional_masks_color,numel(additional_masks_paths),1);
end
% Cortex
[p, msh, lightH] = AFQ_RenderCorticalSurface_ed(Cortex_mask_path,'alpha',0.05,'color',ctx_color);

% other masks
for jj = 1:numel(additional_masks_paths)
    hold on
    mask_path = additional_masks_paths{jj};
%     [p, msh1] = AFQ_RenderCorticalSurface_ed(mask_path,'alpha',0.05,'color',additional_masks_color(jj,:),'newfig',0);
    [p, msh1] = AFQ_RenderCorticalSurface_ed(mask_path,'alpha',0.3,'color',additional_masks_color(jj,:),'newfig',0);
end


fig = gcf;

outdir = fileparts(outFig);
if ~exist(outdir,'dir')
    mkdir(outdir);
end
saveas(fig,outFig)
close(fig);
fprintf('Images saved in:\n%s\n',outFig);
