function [art_ind,tf_resp,dresp,zresp_movstd] = resp_find_sensor_artifacts(resp_sync,time_axis,dt_phys)
% automatic artifact detection to remove periods of resp sensor failure (Phillips MRI scanner resp belt)

% Author: Haatef Pourmotabbed
% 02.10.2024

%%% manual setting of parameters
start_art_thres = 20; % threshold for detecting artifact start points (high derivative points); 70 50 25
low_pow_thres = -0.65; % threshold for detecting periods of low power (low zscore); -0.8

%%%
% find artifact starting points based on high magnitude abrupt changes in signal (using temporal derivative)
dresp = diff(resp_sync);
tf_resp = isoutlier(dresp,'movmean',length(dresp),'ThresholdFactor',start_art_thres);
pf_resp = find(tf_resp);

%%%
% calculate sliding window power (standard deviation) of resp signal
% used to identify periods of low power immediately after the artifact starting points (low power defined as zscore < -0.8)
winsec = 2; L = round(winsec/dt_phys); overlap = 2/3;
n_overlap = round(L*(1-overlap)); N00 = length(resp_sync)-(L-1);
ii = 1:n_overlap:N00; jj = ii + (L-1); N0 = length(ii);

tt = (time_axis(ii) + time_axis(jj))/2;
resp_movstd = [];
for it = 1:N0
    respi = resp_sync(ii(it):jj(it));
    resp_movstd(it,1) = std(respi);
end
zresp_movstd = zscore(resp_movstd);
zresp_movstd(end+1) = zresp_movstd(end);
tt(end+1) = time_axis(end);

%%%%
if ~isempty(pf_resp)
    % remove starting points that are close together (<=30 samples)
    tdf = diff(pf_resp)>30; ppf_resp = [pf_resp(1); pf_resp(1+find(tdf))];
    
    %%%
    % search for periods of low power in a 40 sec window after the artifact starting points
    search_samples = round(40/dt_phys);
    
    art_ind = {}; % loop over starting points
    for ia = 1:length(ppf_resp)
        ppf_resp0 = ppf_resp(ia);
        
        % define 40 sec search space
        if ia ~= length(ppf_resp)
            ppf_resp1 = ppf_resp(ia+1);
            end_search_sample = min(ppf_resp1-1,ppf_resp0+search_samples);
        else
            end_search_sample = min(length(resp_sync),ppf_resp0+search_samples);
        end
        
        % convert search space indices from resp_sync time grid to resp_movstd time grid
        search_loc = find(tt >= time_axis(ppf_resp0) & tt <= time_axis(end_search_sample));
        
        zresp_movstd0 = zresp_movstd(search_loc);
        bad_lia = zresp_movstd0<=low_pow_thres;
        % find period of continuous low power (zscore <= threshold) so remove isolated points
        true_inds = find(bad_lia); stop_inds = find(~bad_lia);
        if ~isempty(true_inds)
            stop_inds0 = stop_inds(stop_inds>=true_inds(1));
            bad_lia0 = bad_lia;
            if ~isempty(stop_inds0)
                bad_lia0(stop_inds0(1):end) = false;
            end
            
            % convert bad indices from resp_movstd time grid to resp_sync time grid
            bad_tt = tt(search_loc(bad_lia0));
            bad_inds_phys = find(time_axis >= bad_tt(1) & time_axis <= bad_tt(end));
            
        else
            bad_inds_phys = [];
        end
        
        if ~isempty(bad_inds_phys)
            art_ind00 = [ppf_resp0; ((ppf_resp0+1):bad_inds_phys(end))'];
        else
            % if no period of low power, reject first few samples following artifact start point
            art_ind00 = (ppf_resp0:min(length(resp_sync),ppf_resp0+6))';
        end
        art_ind(ia,1) = {art_ind00};
    end
    
    %%%
    screenPos = get(0,'screensize');
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    g1 = subplot(3,1,1);
    plot(time_axis(1:end-1),dresp),hold on,plot(time_axis(tf_resp),dresp(tf_resp),'*')
    title('temporal derivative of resp signal')
    g2 = subplot(3,1,2);
    plot(time_axis,resp_sync)
    yval = get(gca,'ylim');
    if ~isempty(art_ind)
        hold on
        for iart = 1:size(art_ind)
            art_ind0 = art_ind{iart};
            art0 = [art_ind0(1),art_ind0(end)];
            patch([time_axis(art0),flip(time_axis(art0))],[yval(1),yval(1),yval(2),yval(2)],'r','FaceAlpha',0.25,'EdgeColor','none')
        end
    end
    title('resp signal')
    g3 = subplot(3,1,3);
    plot(tt,zresp_movstd)
    yval = get(gca,'ylim');
    if ~isempty(art_ind)
        hold on
        for iart = 1:size(art_ind)
            art_ind0 = art_ind{iart};
            art0 = [art_ind0(1),art_ind0(end)];
            patch([time_axis(art0),flip(time_axis(art0))],[yval(1),yval(1),yval(2),yval(2)],'r','FaceAlpha',0.25,'EdgeColor','none')
        end
    end
    title('moving power (std) of resp signal')
    linkaxes([g1 g2 g3],'x')
else
    art_ind = {};
end

end
