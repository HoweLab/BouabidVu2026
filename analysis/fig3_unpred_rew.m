%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% organization
addpath(fullfile(pwd,'common_functions'))
data_dir = 'G:';
coh_mice.cohort1 =  {'UG27','UG28','UG29','UG30','UG31'};
coh_mice.cohort2 = {'AD1','AD2','AD3'};
coh_mice.cohort5 = {'609','610','813','816','875',}; % ignoring 319
mice = struct2cell(structfun(@(x) x(:),coh_mice,'UniformOutput',false));
mice = vertcat(mice{:});
% let's use all fibers in striatum for this; can further reduce later
fib = cohort_fib_table(data_dir,mice,'inclusion_field','in_striatum'); 
fib2 = cohort_fib_table(data_dir,mice); % more restricted

% load corr hotspot
save_dir1 = fullfile(data_dir,'results','1_cross_corr');
cc_map_info = load(fullfile(save_dir1,'map_results.mat'),'info','str');

% directory for saving (interim) results
save_dir3 = fullfile(data_dir,'results','3_unpred_rew');
if ~exist(save_dir3,'dir')
    mkdir(save_dir3)
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 1. get concatenated reward data 
rew_data = load_if_exist(fullfile(save_dir3,'rew_data.mat'));
if isempty(fieldnames(rew_data))
    rew_data = get_all_rew_data(mice,fib,data_dir,'Fc_field','Fc',...
        'Fc_artifact_mask','artifact_mask'); % useful to save this
    save(fullfile(save_dir3,'rew_data.mat'),'-struct','rew_data','-v7.3')
end
 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 2. estimate cross correlation via repeated random split halfs
rew_cc_DA = load_if_exist(fullfile(save_dir3,'rew_cc_DA.mat'));
% trial-by-trial ACh vs trial-by-trial DA peak 
if sum(~ismember(cellfun(@(x) get_mouse_field(x),mice,'UniformOutput',false),fieldnames(rew_cc_DA)))>0
    disp('estimating repeated half-split DA peak corr')
    rew_cc_DA = get_rep_split_peak_rew_cc(rew_data,'DA',5000,...
        'eta_idx',-18:27,'corr_idx',0:9,'ref_idx_of_int',0:18,'do_null',1,...
        'save_after_each_mouse',fullfile(save_dir3,'rew_cc_DA.mat')); 
    save(fullfile(save_dir3,'rew_cc_DA.mat'),'-struct','rew_cc_DA','-v7.3')
end
% trial-by-trial DA vs trial-by-trial ACh peak 
rew_cc_ACh = load_if_exist(fullfile(save_dir3,'rew_cc_ACh.mat'));
if sum(~ismember(cellfun(@(x) get_mouse_field(x),mice,'UniformOutput',false),fieldnames(rew_cc_ACh)))>0
    disp('estimating repeated half-split ACh peak corr')
    rew_cc_ACh = get_rep_split_peak_rew_cc(rew_data,'ACh',5000,...
        'eta_idx',-18:27,'corr_idx',0:9,'ref_idx_of_int',-9:9,'do_null',1,...
        'save_after_each_mouse',fullfile(save_dir3,'rew_cc_ACh.mat'));        
    save(fullfile(save_dir3,'rew_cc_ACh.mat'),'-struct','rew_cc_ACh','-v7.3')    
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% 3. compile data for maps: all striatum
% if exist(fullfile(save_dir3,'map_results.mat'),'file')
%     map_results = load(fullfile(save_dir3,'map_results.mat'));
% else
    % map_results = load(fullfile(save_dir1,'map_results.mat'),'info','str'); % all str, which has sig rew resp
    % % compile results
    % channel_names = {'ACh','DA'};    
    % rew_cc_results.DA = compile_rew_cc(rew_cc_DA,rew_data,fib);
    % rew_cc_results.ACh = compile_rew_cc(rew_cc_ACh,rew_data,fib);
    % for c = 1:numel(channel_names)
    %     channel_name = channel_names{c};
    %     disp(channel_name)
    %     % ALL STRIATUM
    %     map_results.vals.(channel_name).lag = rew_cc_results.(channel_name).lag_mode(:,1);
    %     map_results.vals.(channel_name).r = rew_cc_results.(channel_name).r;
    %     map_results.vals.(channel_name).sig = rew_cc_results.(channel_name).r_p<0.05;
    %     % interp: r
    %     disp('r')
    %     tmp = get_activity_map_interp(map_results.vals.(channel_name).r,fib, map_results.str.info.voxel_size,...
    %         'AP_range',[min(map_results.str.info.AP) max(map_results.str.info.AP)],...
    %         'ML_range',[min(map_results.str.info.ML) max(map_results.str.info.ML)],...
    %         'DV_range',[min(map_results.str.info.DV) max(map_results.str.info.DV)],...
    %         'dist_weighting',true,'incl_plot_info',true);
    %     map_results.interp.(channel_name).vol.r = tmp.vol_01.interp;	% interpolated volume (z)
    %     % map_results.interp.(channel_name).support = tmp.vol_01.support;   % support for each voxel
    %     map_results.interp.(channel_name).support = tmp.vol_01.mouse_support;   % support for each voxel by mouse
    %     map_results.interp.(channel_name).F = tmp.vol_01.interp_F; % interpolant function
    %     % interp: lag
    %     disp('lag')
    %     lag_vals = map_results.vals.(channel_name).lag;
    %     lag_vals(map_results.vals.(channel_name).sig==0) = nan;
    %     tmp = get_activity_map_interp(lag_vals, fib, map_results.str.info.voxel_size,...
    %         'AP_range',[min(map_results.str.info.AP) max(map_results.str.info.AP)],...
    %         'ML_range',[min(map_results.str.info.ML) max(map_results.str.info.ML)],...
    %         'DV_range',[min(map_results.str.info.DV) max(map_results.str.info.DV)],...
    %         'dist_weighting',true,'incl_plot_info',false);
    %     map_results.interp.(channel_name).vol.lag = tmp.vol_01.interp;
    %     save(fullfile(save_dir3,'map_results.mat'),'-struct','map_results')
    % end
% end

% MORE RESTRICTED
% if exist(fullfile(save_dir3,'map_results2.mat'),'file')
%     map_results2 = load(fullfile(save_dir3,'map_results2.mat'));
% else
    map_results2 = load(fullfile(save_dir3,'map_results.mat'),'info','str','vals'); % more restricted
    % compile results
    channel_names = {'ACh','DA'};    
    for c = 1:numel(channel_names)
        channel_name = channel_names{c};

        % ALL STRIATUM
        map_results2.vals.(channel_name).lag = map_results.vals.(channel_name).lag(fib.included==1);
        map_results2.vals.(channel_name).r = map_results2.vals.(channel_name).r(fib.included==1);
        map_results2.vals.(channel_name).sig = map_results2.vals.(channel_name).sig(fib.included==1);
        % interp: r
        tmp = get_activity_map_interp(map_results2.vals.(channel_name).r,fib2, map_results2.str.info.voxel_size,...
            'AP_range',[min(map_results2.str.info.AP) max(map_results2.str.info.AP)],...
            'ML_range',[min(map_results2.str.info.ML) max(map_results2.str.info.ML)],...
            'DV_range',[min(map_results2.str.info.DV) max(map_results2.str.info.DV)],...
            'dist_weighting',true,'incl_plot_info',true);
        map_results2.interp.(channel_name).vol.r = tmp.vol_01.interp;	% interpolated volume (z)
        map_results2.interp.(channel_name).support = tmp.vol_01.mouse_support;   % support for each voxel
        map_results2.interp.(channel_name).F = tmp.vol_01.interp_F; % interpolant function
        % interp: lag
        lag_vals = map_results2.vals.(channel_name).lag;
        lag_vals(map_results2.vals.(channel_name).sig==0) = nan;
        tmp = get_activity_map_interp(lag_vals, fib2, map_results2.str.info.voxel_size,...
            'AP_range',[min(map_results2.str.info.AP) max(map_results2.str.info.AP)],...
            'ML_range',[min(map_results2.str.info.ML) max(map_results2.str.info.ML)],...
            'DV_range',[min(map_results2.str.info.DV) max(map_results2.str.info.DV)],...
            'dist_weighting',true,'incl_plot_info',false);
        map_results2.interp.(channel_name).vol.lag = tmp.vol_01.interp;
        save(fullfile(save_dir3,'map_results2.mat'),'-struct','map_results2')
    end
% end


% let's plot
which_map = 2; % 2 for the more restricted one
if which_map == 1
    results = map_results;
else
    results = map_results2;
end

channel_names = {'DA','ACh'};    
for c = 1:numel(channel_names)
    channel_name = channel_names{c};
    save_prefix = [channel_name '_' num2str(which_map)];
    title_str = [channel_name ' \rightarrow ' channel_names{2/c}];

    % r
    this_vol = results.interp.(channel_name).vol.r;
    mm = prctile(abs(this_vol(:)),95);
    
    % map with alpha
    this_support = get_support_map(results.interp.(channel_name).support,...
        0.25,2);
    this_support(~results.str.striatum_mask)=nan;
    [fig1,fig2] = plot_smooth_maps(this_vol,map_results.str,...
        'support_map',this_support,'support_alpha_scale',.25,...
        'cmap_bounds',[-mm mm],'cmap_levels',[],'str_fill',[.9 .9 .9]);
    sgtitle(['Unpred Rew: ' title_str ' corr'])

    % map without alpha
    this_support = get_support_map(results.interp.(channel_name).support,...
        0.025,2);
    this_vol2 = nan(size(this_vol));
    this_vol2(this_support>0) = this_vol(this_support>0);
    [fig3,~] = plot_smooth_maps(this_vol2,map_results.str,'support_map',[],...
        'cmap_bounds',[-mm mm],'cmap_levels',[],'str_fill',[.9 .9 .9]);
    sgtitle(['Unpred Rew: ' title_str ' corr'])

    % save
    saveas(fig1,fullfile(save_dir3,'figs',[save_prefix '_r_alpha.png']),'png')
    saveas(fig2,fullfile(save_dir3,'figs',[save_prefix '_supp.png']),'png')
    saveas(fig3,fullfile(save_dir3,'figs',[save_prefix '_r.png']),'png')
    close(fig1)
    close(fig2)
    close(fig3)

    % r contour
    [fig4,~] = plot_smooth_maps(this_vol2,map_results.str,'cmap_levels',10,'cmap_option','gray','cmap_bounds',prctile(this_vol(:),[5 95]));
    sgtitle(['Unpred Rew: ' title_str ' corr'])
    saveas(fig4,fullfile(save_dir3,'figs',[save_prefix '_r_contour.png']),'png')
    close(fig4)

    % lag
    this_vol = map_results.interp.(channel_name).vol.lag;
    this_vol2 = nan(size(this_vol));
    this_vol2(this_support>0) = this_vol(this_support>0);
    mm = prctile(abs(this_vol(:)),99.5);
    [fig5,~] = plot_smooth_maps(this_vol2,map_results.str,'cmap_bounds',[0 9],'cmap_option','parula','cmap_levels',[]);
    sgtitle(['Unpred Rew: ' title_str ' lag'])
    saveas(fig5,fullfile(save_dir3,'figs',[save_prefix '_lag.png']),'png')
    close(fig5)
end



% % % 3b. actual moran, based on geometric mouse neighborhood
% % let's do a priority order
% [~,i_idx] = sort(cc_lags_distr.lag_gm.gm.ComponentProportion,'descend');
% for j = 1:numel(i_idx)
%     i = i_idx(j);
%     if ~isfield(map_results.moran,['gmm_' num2str(i)])
%         disp(['gmm_' num2str(i) ': calculating local Moran''s I and null distr']);
%         neighborhood_width = map_results.moran.neighborhood.mouse_neighborhood.vox;        
%         data = map_results.interp.(['gmm_' num2str(i)]).vol;
%         map_results.moran.(['gmm_' num2str(i)]) = ...
%             local_morans_I_bootstrap_null(...
%             fib,map_results.vals.r(:,i),...
%             map_results.str.info.voxel_size,'n_it',10000,'batch_size',1000,...
%             'AP_range',[min(map_results.str.info.AP) max(map_results.str.info.AP)],...
%             'ML_range',[min(map_results.str.info.ML) max(map_results.str.info.ML)],...
%             'DV_range',[min(map_results.str.info.DV) max(map_results.str.info.DV)],...
%             'prctiles',[95 97.5 99 99.5 99.9],'save_null',fullfile(save_dir1,['null_moran_gmm_' num2str(i) '.mat']),...
%             'weight_matrix',ones(neighborhood_width,neighborhood_width,neighborhood_width));
%         save(fullfile(save_dir1,'map_results.mat'),'-struct','map_results','-v7.3')
%     end
% end
% % 3c. significant hotspot
% for i = 1:numel(lag_signs)
%     if ~isfield(map_results.moran.(['gmm_' num2str(i)]),'sig')    
%         map_results.moran.(['gmm_' num2str(i)]) = local_morans_I_sig_moran(...
%             map_results.moran.(['gmm_' num2str(i)]),...
%             fullfile(save_dir1,['null_moran_gmm_' num2str(i) '.mat']),...
%             'mask',map_results.str.striatum_mask,'generate_rand',10000);  
%         save(fullfile(save_dir1,'map_results.mat'),'-struct','map_results','-v7.3')
%     end
% end

% 
% 
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 3. maps
% 
% % size & striatum mask
% 
% % smooth maps and moran calculations
% results = struct;
% 
% % vals
% results.vals.r = rew_cc.dominant.corr_r;
% results.vals.p = rew_cc.dominant.p;
% results.vals.lat = rew_cc.dominant.lat;
% results.vals.dff_ach = rew_cc.dominant.dff_ach;
% results.vals.cluster = vec(kmeans([results.vals.r,results.vals.lat],2));
% 
% % smooth maps
% tmp = smooth_activity_map_interp_smoothed(results.vals.r, fib,...
%     str.info.voxel_size,'AP_range',[min(str.info.AP) max(str.info.AP)],...
%     'ML_range',[min(str.info.ML) max(str.info.ML)],...
%     'DV_range',[min(str.info.DV) max(str.info.DV)],'gaussian_sigma',2);  
% results.smooth = tmp.vol_01.smooth;
% 
% % moran
% results.moran = local_morans_I(results.smooth,'weight_matrix',ones(21,21,21));
% 
% % null moran (this can take a while -- easier to run this on the side
% % and save out results and then come back to it)
% null_moran = local_morans_I_bootstrap_null(...
%     fib,results.vals.r,voxel_size,...
%     'AP_range',[min(str.info.AP) max(str.info.AP)],...
%     'ML_range',[min(str.info.ML) max(str.info.ML)],...
%     'DV_range',[min(str.info.DV) max(str.info.DV)]);
% 
% % significant hotspot
% results.sig_moran = local_morans_I_sig_moran(results.smooth,...
%     results.moran,null_moran,'dominant','mask',str.striatum_mask);
% 
% % correlation hotspot comparison
% results.sig_moran.corr_hotspot_overlap = hotspot_comparison(...
%     results.sig_moran.rand,results.sig_moran.vox,...
%     str.info.DV,str.info.ML,str.info.AP,...
%     corr_hotspot.sig_moran.rand,corr_hotspot.sig_moran.vox,...
%     corr_hotspot.str.info.DV,corr_hotspot.str.info.ML,corr_hotspot.str.info.AP);
% 
% % save for convenience
% results.str = str;
% save(fullfile(save_dir3,'unpred_rew_dominant_results.mat'),'-struct','results')
%     
% %%   
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % 4. results figs
% results = load(fullfile(save_dir3,'unpred_rew_dominant_results.mat'));
% 
% % scatter plot
% plot_lag_corr_scatter(results.vals.r,results.vals.lat/18*1000,...
%     'lat_bins',[-500:(1000/18):500],'clust_id',results.vals.cluster);
% 
% % smooth maps
% ur_outlines = get_mask_projection_outlines(results.sig_moran.map,...
%     results.str,'apply_str_mask',1,'proj_orientations',{'axial','sagittal'});
% corr_outlines = get_mask_projection_outlines(corr_hotspot.sig_moran.map,...
%     corr_hotspot.str,'apply_str_mask',1,'proj_orientations',{'axial','sagittal'});
% outlines.axial = [ur_outlines.axial; corr_outlines.axial];
% outlines.sagittal = [ur_outlines.sagittal; corr_outlines.sagittal];
% plot_smooth_maps(results.smooth,results.str,'outlines',outlines);
% 
% % in-v-out violin
% plot_violin_in_out(results.vals.r,fib,corr_hotspot.str,corr_hotspot.sig_moran.map)
% 
% % venn diagrams of hotspot comparisons (title has #voxels)
% plot_hotspot_comparison_venn(results.sig_moran.corr_hotspot_overlap)
    

%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% get_all_rew_data
function rew_data = get_all_rew_data(mice,fib,data_dir,varargin)

    %%%  parse optional inputs %%%
    ip = inputParser;
    ip.addParameter('eta_idx',-18:27);
    ip.addParameter('channel_names',{'ACh','DA'});  % channel names
    ip.addParameter('Fc_field','Fc');               % which DF/F field to use
    ip.addParameter('Fc_artifact_mask',[]);         % the field which contains the artifact mask; leave blank if N/A
    ip.addParameter('datafile_suffix','');          % datafile format [mouse]_[expdir][datafile_suffix].mat; default '', assume format MOUSE_EXPDIR.mat 
    ip.parse(varargin{:});
    for j=fields(ip.Results)'
        eval([j{1} '=ip.Results.' j{1} ';']);
    end

    rew_data = struct;
    for m = 1:numel(mice)
        mouse = mice{m};    
        mouse_field = get_mouse_field(mouse);
        str_rois = fib.ROI_orig(strcmp(fib.mouse,mouse));

        % loop over data, keeping only unpred rew sessions, i.e.,
        % folders end in 'r'
        exp_dirs = dir(fullfile(data_dir,mouse));
        is_dirs = [exp_dirs.isdir];
        exp_dirs = {exp_dirs.name}';
        exp_dirs = exp_dirs(is_dirs);
        exp_dirs = exp_dirs(~startsWith(exp_dirs,'.'));
        
        % further filter depending on the 
        if sum(endsWith(exp_dirs,'r')) > 0
            exp_dirs = exp_dirs(endsWith(exp_dirs,'r'));
            within_task = 0;
        else
            within_task = 1; % if there aren't 'r' experiments, then the unpredicted rewards are embedded within the Pav task
        end
        
        % tmp cells for reward triggered averages
        tmp = struct;
        for n = 1:2
            tmp.(channel_names{n}) = cell(0,0);
        end        
        for d = 1:numel(exp_dirs)
            data = load(fullfile(data_dir,mouse,exp_dirs{d},[mouse '_' exp_dirs{d} datafile_suffix '.mat']));
            if ~isempty(data.(channel_names{1}).(Fc_field)) && ~isempty(data.(channel_names{2}).(Fc_field))
                for n = 1:numel(channel_names)
                    if within_task == 0
                        rew_info = get_reward_info(data.(['behav_' channel_names{n}]));
                        these_rew = rew_info.rew_lick(~isnan(rew_info.rew_lick)); % trigger on consumption                        
                    else
                        rew_info = pav2cue_getTrialTimes(data.(['behav_' channel_names{n}]));
                        these_rew = rew_info.unpredRewLick(~isnan(rew_info.unpredRewLick)); % trigger on consumption
                    end
                    this_fc = data.(channel_names{n}).(Fc_field);
                    if ~isempty(Fc_artifact_mask)
                        this_fc(data.(channel_names{n}).(Fc_artifact_mask)) = nan;                        
                    end
                    this_fc = this_fc(:,str_rois);
                    eta = eventTriggeredAverage(this_fc, these_rew, eta_idx(1),eta_idx(end),'nullDistr',1,'bootstrapN',1);
                    tmp.(channel_names{n})(end+1,:) = [{eta} {data.(channel_names{n}).(Fc_field)(:,str_rois)}];
                end
            end   
        end
        for n = 1:numel(channel_names)
            eta = eta_combine(tmp.(channel_names{n}));
            eta = eta_sig(eta,'sig_idx',[find(eta_idx==0) find(eta_idx==18)]); % significance assessed 0-1s
            rew_data.(mouse_field).(channel_names{n}) = eta;
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% get_overall_peak_rew_cc
function results = get_overall_peak_rew_cc(rew_data,ref_channel,null_it,varargin)

    %%%  parse optional inputs %%%
    ip = inputParser;
    ip.addParameter('eta_idx',-18:27);          % event triggered average indices
    ip.addParameter('corr_idx',0:9);            % window of channel_2 data after channel_1 event to correlate
    ip.addParameter('ref_idx_of_int',0:18);     % window of data to look for event in channel_1
    ip.addParameter('loc_tr_window',9);         % window of data to look for event in channel_1; this might be a bit reduncant with corr_idx
    ip.addParameter('event_polarity',1);        % peak(1) or trough(-1) channel_1 event
    ip.addParameter('update_n',500);            % how often to update via display
    ip.parse(varargin{:});
    for j=fields(ip.Results)'
        eval([j{1} '=ip.Results.' j{1} ';']);
    end
    
    % loop
    mice = fieldnames(rew_data);
    ch1 = ref_channel;
    ch2 = setdiff(fieldnames(rew_data.(mice{1})),ch1); 
    ch2 = ch2{1};
    
    for m = 1:numel(mice)
        mouse = mice{m};         
        disp(['   ' mouse])
        ch1_act = rew_data.(mouse).(ch1).activity;
        ch2_act = rew_data.(mouse).(ch2).activity;
        % correlate ch2 (e.g., ACh) with ch1 (e.g., DA) peak magnitude
        mouse_corr = raster_transient_correlation(ch1_act,ch2_act,event_polarity,...
            'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
            'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);      
        null_r = nan(null_it,size(ch1_act,2));
        % now null: shuffle the trials
        for i = 1:null_it      
            if rem(i,update_n) == 0
                disp(['     ' num2str(i)])
            end
            this_ch2 = ch2_act(:,:,randperm(size(ch2_act,3)));
            this_corr = raster_transient_correlation(ch1_act,this_ch2,event_polarity,...
                'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
                'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);                                        
            null_r(i,:) = max(abs(this_corr.corr.corr_r));
        end
        for r = 1:size(ch1_act,2)
            this_null_r = transpose(null_r(:,r));
            this_corr = abs(mouse_corr.corr.corr_r(:,r));
            mouse_corr.corr.null_p(:,r) = sum(repmat(this_null_r,size(this_corr,1),1) > this_corr,2)/numel(this_null_r);        
        end
        results.(mouse) = mouse_corr;
    end
end
        


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% get_rep_split_DA_peak_rew_cc
function results = get_rep_split_peak_rew_cc(rew_data,ref_channel,rep_it,varargin)

    %%%  parse optional inputs %%%
    ip = inputParser;
    ip.addParameter('eta_idx',-18:27);          % event triggered average indices
    ip.addParameter('corr_idx',0:9);            % window of channel_2 data after channel_1 event to correlate
    ip.addParameter('ref_idx_of_int',0:18);     % window of data to look for event in channel_1
    ip.addParameter('loc_tr_window',9);         % window of data to look for event in channel_1; this might be a bit reduncant with corr_idx
    ip.addParameter('event_polarity',1);        % peak(1) or trough(-1) channel_1 event
    ip.addParameter('update_n',100);            % how often to update via display
    ip.addParameter('do_null',1 );              % also do a null shuffle
    ip.addParameter('save_after_each_mouse',[]);% if a path is supplied, will save output after each mouse
    ip.parse(varargin{:});
    for j=fields(ip.Results)'
        eval([j{1} '=ip.Results.' j{1} ';']);
    end
    
    % setup
    results = load_if_exist(save_after_each_mouse);
    mice = fieldnames(rew_data);
    ch1 = ref_channel;
    ch2 = setdiff(fieldnames(rew_data.(mice{1})),ch1); 
    ch2 = ch2{1};
        
    % loop
    for m = 1:numel(mice)
        mouse = mice{m};         
        disp(['   ' mouse])     
        ch1_act = rew_data.(mouse).(ch1).activity;
        ch2_act = rew_data.(mouse).(ch2).activity;
        
        if ~isfield(results, mouse)            
            % initialize
            results.(mouse).lag_idx.AB = nan(rep_it,size(ch1_act,2));
            results.(mouse).r.AB = nan(rep_it,size(ch1_act,2));
            results.(mouse).lag_idx.BA = nan(rep_it,size(ch1_act,2));
            results.(mouse).r.BA = nan(rep_it,size(ch1_act,2));
            if do_null == 1            
                results.(mouse).null.lag_idx.AB = nan(rep_it,size(ch1_act,2));
                results.(mouse).null.r.AB = nan(rep_it,size(ch1_act,2));
                results.(mouse).null.max_abs_r.A = nan(rep_it,size(ch1_act,2));
                results.(mouse).null.lag_idx.BA = nan(rep_it,size(ch1_act,2));
                results.(mouse).null.r.BA = nan(rep_it,size(ch1_act,2));
                results.(mouse).null.max_abs_r.B = nan(rep_it,size(ch1_act,2));
            end
            i_start = 1;
            
        elseif size(results.(mouse).lag_idx.AB,1) < rep_it
            i_done = size(results.(mouse).lag_idx.AB,1);
            i_start = i_done+1;
            % initialize
            results.(mouse).lag_idx.AB = [results.(mouse).lag_idx.AB;...
                nan(rep_it-i_done,size(ch1_act,2))];
            results.(mouse).r.AB = [results.(mouse).r.AB;...
                nan(rep_it-i_done,size(ch1_act,2))];
            results.(mouse).lag_idx.BA = [results.(mouse).lag_idx.BA;...
                nan(rep_it-i_done,size(ch1_act,2))];
            results.(mouse).r.BA = [results.(mouse).r.BA;...
                nan(rep_it-i_done,size(ch1_act,2))];
            if do_null == 1            
                results.(mouse).null.lag_idx.AB = ...
                    [results.(mouse).null.lag_idx.AB;...
                    nan(rep_it-i_done,size(ch1_act,2))];
                results.(mouse).null.r.AB = ...
                    [results.(mouse).null.r.AB;...
                    nan(rep_it-i_done,size(ch1_act,2))];
                results.(mouse).null.max_abs_r.A = ...
                    [results.(mouse).null.max_abs_r.A;...
                    nan(rep_it-i_done,size(ch1_act,2))];
                results.(mouse).null.lag_idx.BA = ...
                    [results.(mouse).null.lag_idx.BA;...
                    nan(rep_it-i_done,size(ch1_act,2))];
                results.(mouse).null.r.BA = ...
                    [results.(mouse).null.r.BA;...
                    nan(rep_it-i_done,size(ch1_act,2))];
                results.(mouse).null.max_abs_r.B = ...
                    [results.(mouse).null.max_abs_r.B;...
                    nan(rep_it-i_done,size(ch1_act,2))];
            end
        else
            i_start = rep_it;
        end
        if i_start<rep_it

            for i = i_start:rep_it

                if rem(i,update_n) == 0
                    disp(['     ' num2str(i)])
                end

                % random half-splits: 
                % split 1 estimates the lag, split 2 estimates the magnitude
                rand_idx = randperm(size(ch1_act,3));
                split_i = floor(size(ch1_act,3)/2);
                % first half
                splitA = rand_idx(1:split_i);            
                ch1_splitA = ch1_act(:,:,splitA);
                ch2_splitA = ch2_act(:,:,splitA);


                % second half
                splitB = rand_idx((split_i+1):numel(rand_idx));            
                ch1_splitB = ch1_act(:,:,splitB);            
                ch2_splitB = ch2_act(:,:,splitB);

                % split 1
                mouse_corrA = raster_transient_correlation(ch1_splitA,ch2_splitA,event_polarity,...
                    'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
                    'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);      

                % split 2
                mouse_corrB = raster_transient_correlation(ch1_splitB,ch2_splitB,event_polarity,...
                    'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
                    'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);   

                % get lag of strongest corr from A, corr strength at that lag from B
                [~,best_lagA] = max(abs(mouse_corrA.corr.corr_r));
                [~,best_lagA_idx] = max(abs(mouse_corrA.corr.corr_r),[],'linear');
                corrB_at_best_lagA = mouse_corrB.corr.corr_r(best_lagA_idx);

                % get lag of strongest corr from B, corr strength at that lag from A
                [~,best_lagB] = max(abs(mouse_corrB.corr.corr_r));
                [~,best_lagB_idx] = max(abs(mouse_corrB.corr.corr_r),[],'linear');
                corrA_at_best_lagB = mouse_corrA.corr.corr_r(best_lagB_idx);

                % add to results
                results.(mouse).lag_idx.AB(i,:) = best_lagA;
                results.(mouse).lag_idx.BA(i,:) = best_lagB;
                results.(mouse).r.AB(i,:) = corrB_at_best_lagA;
                results.(mouse).r.BA(i,:) = corrA_at_best_lagB;

                % if we're doing a null distribution too
                if do_null == 1

                    splitA_shuffle = splitA(randperm(numel(splitA)));
                    ch2_splitA_sh = ch2_act(:,:,splitA_shuffle);
                    splitB_shuffle = splitB(randperm(numel(splitB)));
                    ch2_splitB_sh = ch2_act(:,:,splitB_shuffle);

                    mouse_corrAsh = raster_transient_correlation(ch1_splitA,ch2_splitA_sh,event_polarity,...
                        'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
                        'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);    

                    mouse_corrBsh = raster_transient_correlation(ch1_splitB,ch2_splitB_sh,event_polarity,...
                        'input_idx',eta_idx,'ref_idx_of_int',ref_idx_of_int,...
                        'corr_idx_of_int',corr_idx,'local_transient_window',loc_tr_window);                   

                    % get lag of strongest corr from A, corr strength at that lag from B
                    [max_rA,best_lagA] = max(abs(mouse_corrAsh.corr.corr_r));
                    [~,best_lagA_idx] = max(abs(mouse_corrAsh.corr.corr_r),[],'linear');
                    corrB_at_best_lagA = mouse_corrBsh.corr.corr_r(best_lagA_idx);

                    % get lag of strongest corr from B, corr strength at that lag from A
                    [max_rB ,best_lagB] = max(abs(mouse_corrBsh.corr.corr_r));
                    [~,best_lagB_idx] = max(abs(mouse_corrBsh.corr.corr_r),[],'linear');
                    corrA_at_best_lagB = mouse_corrAsh.corr.corr_r(best_lagB_idx);

                    % add to results
                    results.(mouse).null.lag_idx.AB(i,:) = best_lagA;
                    results.(mouse).null.lag_idx.BA(i,:) = best_lagB;
                    results.(mouse).null.r.AB(i,:) = corrB_at_best_lagA;
                    results.(mouse).null.r.BA(i,:) = corrA_at_best_lagB;
                    results.(mouse).null.max_abs_r.A(i,:) = max_rA;
                    results.(mouse).null.max_abs_r.B(i,:) = max_rB;
                end            
            end

            if ~isempty(save_after_each_mouse)
                save(save_after_each_mouse,'-struct','results','-v7.3')
            end
        end
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% compile_rew_cc
function results = compile_rew_cc(rew_cc_data,rew_data,fib,varargin)

%%%  parse optional inputs %%%
ip = inputParser;
ip.addParameter('sweep_dir','AB'); % default is AB (lag from splitA, corr from splitB)
ip.parse(varargin{:});
for j=fields(ip.Results)'
    eval([j{1} '=ip.Results.' j{1} ';']);
end
% initialize
results = struct;
results.lag_mode = nan(size(fib,1),2);
results.r = nan(size(fib,1),1);
results.r_p = nan(size(fib,1),1);
results.sig.DA = nan(size(fib,1),2);
results.sig.ACh = nan(size(fib,1),2);
% setup
mice = unique(fib.mouse);
for m = 1:numel(mice)
    mouse = mice{m};        
    mouse_idx = find(strcmp(fib.mouse,mouse));
    n = size(rew_cc_data.(get_mouse_field(mouse)).lag_idx.(sweep_dir),1);
    % lag: mode and weight
    [this_mode,this_count] = mode(rew_cc_data.(get_mouse_field(mouse)).lag_idx.(sweep_dir));
    results.lag_mode(mouse_idx,:) = [vec(this_mode)-1 vec(this_count/n)];
    % correlation
    this_r = mean(rew_cc_data.(get_mouse_field(mouse)).r.(sweep_dir));
    this_r_p = sum(rew_cc_data.(get_mouse_field(mouse)).null.max_abs_r.(sweep_dir(2))>abs(this_r))/n;
    results.r(mouse_idx) = vec(this_r);
    results.r_p(mouse_idx) = vec(this_r_p);
    % significant dynamic
    results.sig.DA(mouse_idx,:) = rew_data.(get_mouse_field(mouse)).DA.sig_cols;
    results.sig.ACh(mouse_idx,:) = rew_data.(get_mouse_field(mouse)).ACh.sig_cols;
end
end
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% pav2cue_getTrialTimes
%
% function output = pav2cue_getTrialTimes(behav)
%
% This function takes as input the path to a behavior file, or the struct
% itself, and returns a struct, with fields:
%   -trial          the trial number
%   -cue            1 or 2 (see behav.experimentSetup.exp.cue_freq to know
%                   which is which)
%   -cue_ID         the frequency in kHz (-1 if LED)
%   -level_analog   brightness or relative volume (actual level)
%   -level_cat      brightness or relative volume (categorical, 
%                   coded as 1, 2, 3, least to most salient)
%   -cueStart       index for cue starts 
%   -cueEnd         index for cue ends
%   -rew            whether the trial was rewarded (1) or not (0)
%   -rewOn          index for reward delivery
%   -rewLick        index of first lick after reward delivery
%   -trialTimes     trial time in s (how long from start of cue to end of cue)
%   -unpredRewOn    onset index of unpredicted reward
%   -unpredRewLIck  index for first lick after unpredicted reward
%   -unpredRewSize  size of unpredicted rewards
%   -fr             framerate (NOTE: ASSUMES INTEGER RATE)
% 
%
% Mai-Anh, updated 12/10/2021
% updated 2/1/2022 to handle the case where the imaging camera starts after
%                      the task has already begun
% updated 2/22/22 for more general use
%
function output = pav2cue_getTrialTimes(behav)

% load if it's a path
if ~isstruct(behav)
    if ~endsWith(behav,'.mat')
        behav = [behav '.mat'];
    end
    behav = load(behav);
end
trialInfo = behav.experimentSetup.exp.trials;
rewInfo = getRewInfo(behav);

% preallocate
output.trial = trialInfo.trialNum;
output.cue = trialInfo.cueRL;
output.cue_ID = transpose(behav.experimentSetup.exp.cue_freq(trialInfo.cueRL));
output.level_analog = transpose(behav.experimentSetup.exp.cue_relativeVol(trialInfo.cueRL));
output.level_cat = nan(size(output.level_analog));
output.cueStart = nan(size(output.trial));
output.rew = trialInfo.rew;
output.rewOn = nan(size(output.trial));
output.rewLick = nan(size(output.trial));
output.cueEnd = nan(size(output.trial));

cueFields = {'',''};
for i = 1:2
    if behav.experimentSetup.exp.cue_freq(i)==-1
        if isfield(behav.experimentSetup.exp,'stim_driver_freq') &&...
                behav.experimentSetup.exp.stim_driver_freq >0
            cueFields{i} = 'stimulus_led';
        else
            cueFields{i} = 'stimulus_led_analog';
        end
    else
        cueFields{i} = ['stimulus_sound' num2str(i)];
    end
end

% cue onsets and offsets & IDs so that we can match in case the first trial
% isn't recorded
stim_on = [];
stim_off = [];
stim_on_id = [];
stim_off_id = [];
stim_thresh = .1;
for i = 1:2
    stim_field = behav.(cueFields{i});
    stim_on = [stim_on; find(diff(stim_field>stim_thresh)==1)+1];
    stim_on_id = [stim_on_id; ones(numel(find(diff(stim_field>stim_thresh)==1)),1)*i];
    stim_off = [stim_off; find(diff(stim_field>stim_thresh)==-1)+1];
    stim_off_id = [stim_off_id; ones(numel(find(diff(stim_field>stim_thresh)==-1)),1)*i];
end
% in case we have mismatch
[stim_on,on_sort_idx]= sort(stim_on);
stim_on_id = stim_on_id(on_sort_idx);
[stim_off,off_sort_idx] = sort(stim_off);
stim_off_id = stim_off_id(off_sort_idx);
if stim_off(1)<stim_on(1)
    stim_off = stim_off(2:end);
    stim_off_id = stim_off_id(2:end);
end
if stim_on(end)>stim_off(end)
    stim_on = stim_on(1:end-1);
    stim_on_id = stim_on_id(1:end-1);
end
startTrial = strfind(trialInfo.cueRL', stim_on_id');
output.cueStart(startTrial:(startTrial+numel(stim_on)-1),1) = stim_on;
output.cueEnd(startTrial:(startTrial+numel(stim_off)-1),1) = stim_off;
output.trialTimes(startTrial:(startTrial+numel(stim_off)-1),1) = behav.timestamp(stim_off)-behav.timestamp(stim_on);

% let's add the reward onsets
for i = 1:numel(output.trial)
    if sum(rewInfo.rewOn>output.cueStart(i) & rewInfo.rewOn<output.cueEnd(i)) == 1
        output.rewOn(i) = rewInfo.rewOn((rewInfo.rewOn>output.cueStart(i) & rewInfo.rewOn<output.cueEnd(i)));
        output.rewLick(i) = rewInfo.lickOnset((rewInfo.rewOn>output.cueStart(i) & rewInfo.rewOn<output.cueEnd(i)));
    end
end

% level category
for i = 1:2
    thisCue = output.cue==i;
    levels = sort(unique(output.level_analog(thisCue)));
    for j = 1:numel(levels)
        thisCueLevel = output.cue==i & output.level_analog == levels(j);
        output.level_cat(thisCueLevel) = j;
    end
end    

% truncate uncompleted trials
output_fields = fieldnames(output);
keep_trials = ~isnan(output.cueEnd);
for f = 1:numel(output_fields)
    output.(output_fields{f}) = output.(output_fields{f})(keep_trials);
end

% unpredicted rewards
% include a +/-1 allowance to figure out which rewards were unpredicted
[UR,idx] = setdiff(rewInfo.rewOn,output.rewOn);
URsize = rewInfo.rewSize(idx);
output.unpredRewOn = UR;
output.unpredRewLick = rewInfo.lickOnset(idx);
output.unpredRewSize = URsize;

% add frame rate (assume integer)
output.fr = round(1/nanmean(diff(behav.timestamp)));
end
     