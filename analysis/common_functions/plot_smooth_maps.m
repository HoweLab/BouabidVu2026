% plot_smooth_maps
%
% plot axial and sagittal mean projections with striatal outlines
% str = the returned output from get_striatum_vol_mask.m 
% other_vals = a cell array of binary volumes, from which to draw contour
% outlines
%
% Mai-Anh Vu, 2026
%
function [map_fig, support_fig] = plot_smooth_maps(this_map,str,varargin)

%%%  parse optional inputs %%%
ip = inputParser;
% directories and atlas: see https://github.com/HoweLab/MultifiberLocalization    
ip.addParameter('outlines',[]);             % outlines to plot (see get_mask_projection_outlines)
ip.addParameter('cmap_bounds',[]);          % values for caxis; otherwise will be [-1 1]*99.5th percentile of axial map
ip.addParameter('cmap_levels',[]);          % for discretized map, the number of levels
ip.addParameter('cmap_option','redblue');   % cmap option
ip.addParameter('support_map',[]);          % if supplied, a second map will be plotted with support values
ip.addParameter('support_alpha',true);      % if set to 1, the support map will be used to adjust the alpha values
ip.addParameter('support_alpha_scale',1);   % if set to 1, the support map will be used to adjust the alpha values
ip.addParameter('colorbar_label',[]);
ip.addParameter('font_size',16);   
ip.addParameter('str_fill',[1 1 .9]);
ip.parse(varargin{:});
for j=fields(ip.Results)'
    eval([j{1} '=ip.Results.' j{1} ';']);
end

% calculate projections
axial_vol = get_volume_projection(this_map,'axial','mask',str.striatum_mask,'mask_replace',nan);
sagittal_vol = get_volume_projection(this_map,'sagittal','mask',str.striatum_mask,'mask_replace',nan);

% if we are using a support map to set alpha
plot_support_map = ~isempty(support_map); % if we supplied one, plot it
if support_alpha || ~isempty(support_map) 
    if isempty(support_map) % if no support map supplied, support map is just ~isnan, with max projection
        support_map = ~isnan(this_map);
        proj = 'max';
    else
        proj = 'mean';
    end
    axial_sup = get_volume_projection(support_map,'axial','proj',proj,'mask',str.striatum_mask,'mask_replace',0);
    sagittal_sup = get_volume_projection(support_map,'sagittal','proj',proj,'mask',str.striatum_mask,'mask_replace',0);
end

% cmap_bounds: default is symmetric, thresholded at 99.5th prctile of
% abs(axial_map), redblue map
if isempty(cmap_bounds)
    cmap_bounds = [-1 1]*prctile(abs(axial_vol(:)),99.5);
end
if ~isempty(cmap_levels)
    eval(['cmap = ' cmap_option '(' num2str(cmap_levels) ');'])
else
    eval(['cmap = ' cmap_option '(256);'])
end
% get outlines of axial and sagittal mask projections and add to the 
% top of the list of outlines to plot
if isempty(outlines)
    outlines.axial = [];
    outlines.sagittal = [];
end
proj_orientations = {'axial','sagittal'};
str_outlines = get_mask_projection_outlines(str.striatum_mask,str,...
    'apply_str_mask',0,'proj_orientations',proj_orientations);
for p = 1:numel(proj_orientations)
    outlines.(proj_orientations{p}) = ...
        [str_outlines.(proj_orientations{p});...
        outlines.(proj_orientations{p})];
end
     
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% now plot maps
map_fig = figure('Position',[100 100 450 800]);

%%% axial
subplot(2,1,1)
if ~isempty(str_fill)
    fill(str_outlines.axial{1},str_outlines.axial{2},str_fill)
end
hold on
hi = imagesc(axial_vol,'XData',str.info.ML,'YData',str.info.AP);
if support_alpha
    set(hi, 'AlphaData', min(axial_sup/support_alpha_scale,1))
end
% plot contours (will be black - can change later in illustrator)
for v = 1:size(outlines.axial,1)
    plot(outlines.axial{v,1},outlines.axial{v,2},'-k') 
end
caxis(cmap_bounds)
colormap(cmap)
set(gca,'XDir','Normal','YDir','normal','FontSize',font_size)
xlabel('Medial \leftrightarrow Lateral')
ylabel('Posterior \leftrightarrow Anterior')
axis equal
cb = colorbar;
cb.TickLabels(2:end-1) = {''};
if ~isempty(colorbar_label)
    cb.Label.FontSize = font_size;
    cb.Label.String = colorbar_label;
    cb.Label.Rotation = 270;
end        


%%% sagittal
subplot(2,1,2)
if ~isempty(str_fill)
    fill(str_outlines.sagittal{1},str_outlines.sagittal{2},str_fill)
end
hold on
hi = imagesc(sagittal_vol,'XData',str.info.AP,'YData',str.info.DV);
if support_alpha
    set(hi, 'AlphaData', min(sagittal_sup/support_alpha_scale,1))
end
% plot contours (will be black - can change later in illustrator)
for v = 1:size(outlines.sagittal,1)
    plot(outlines.sagittal{v,1},outlines.sagittal{v,2},'-k') 
end
caxis(cmap_bounds)
colormap(cmap)
set(gca,'XDir','reverse','YDir','normal','FontSize',font_size) % for whatever reason, I like anterior on the left
xlabel('Anterior \leftrightarrow Posterior')
ylabel('Ventral \leftrightarrow Dorsal')
axis equal  

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% now plot support
if plot_support_map

    support_fig = figure('Position',[100 100 450 800]);
    
    %%% axial
    subplot(2,1,1)
    if ~isempty(str_fill)
        fill(str_outlines.axial{1},str_outlines.axial{2},str_fill)
    end
    hold on
    hi = imagesc(axial_sup,'XData',str.info.ML,'YData',str.info.AP);
    set(hi,'AlphaData',~isnan(axial_sup))
    % plot contours (will be black - can change later in illustrator)
    for v = 1:size(outlines.axial,1)
        plot(outlines.axial{v,1},outlines.axial{v,2},'-k') 
    end
    caxis([0 .5])
    colormap(flipud(gray))
    set(gca,'XDir','Normal','YDir','normal','FontSize',font_size)
    xlabel('Medial \leftrightarrow Lateral')
    ylabel('Posterior \leftrightarrow Anterior')
    axis equal
    cb = colorbar;
    cb.TickLabels(2:end-1) = {''};
    if ~isempty(colorbar_label)
        cb.Label.FontSize = font_size;
        cb.Label.String = 'Support';
        cb.Label.Rotation = 270;
    end        
    
    
    %%% sagittal
    subplot(2,1,2)
    if ~isempty(str_fill)
        fill(str_outlines.sagittal{1},str_outlines.sagittal{2},str_fill)
    end
    hold on
    hi = imagesc(sagittal_sup,'XData',str.info.AP,'YData',str.info.DV);    
    % plot contours (will be black - can change later in illustrator)
    for v = 1:size(outlines.sagittal,1)
        plot(outlines.sagittal{v,1},outlines.sagittal{v,2},'-k') 
    end
    caxis([0 .5])
    colormap(flipud(gray))
    set(gca,'XDir','reverse','YDir','normal','FontSize',font_size) % for whatever reason, I like anterior on the left
    xlabel('Anterior \leftrightarrow Posterior')
    ylabel('Ventral \leftrightarrow Dorsal')
    axis equal  
else
    support_fig = [];
end

end    