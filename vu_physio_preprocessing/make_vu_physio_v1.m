function [OUT_p,REGS] = make_vu_physio_v1(ppg_sync,resp_sync,mr_sync,fs_phys,TR_s,nframes,outfile,outfile_o,outfile_fig0,DISP)

% code for preparing physiological data and forming HR and RV regressors
% adapted from Author: Catie Chang
% edited by Haatef Pourmotabbed 5.4.2023

rv_edit_flag = 0; % flag to edit previously saved resp artifacts
nan_tol = 0.2; % upper limit for percent of missing resp time points in window to compute RV

screenPos = get(0,'screensize');
nfig = 0;

dt_phys = 1/fs_phys;
time_axis = [0:dt_phys:length(resp_sync)*dt_phys-dt_phys];
np = length(resp_sync);

% view the data
if DISP
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    g1 = subplot(311); plot(mr_sync); title('MRI triggers');
    g2 = subplot(312); plot(ppg_sync); title('PPG (Cardiac)');
    g3 = subplot(313); plot(resp_sync); title('Respiation');
    linkaxes([g1 g2 g3],'x');
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
end

%%
% extract heart beats 
% ------------------------------------------ %
card_dat = ppg_sync;  % raw cardiac trace, *aligned with fMRI scan*

% band-pass filter to help peak detection
fcut_BPF = [0.5,2];
Fn = fs_phys/2;
Wn = fcut_BPF/Fn; Nb = 2;
[B, A] = butter(Nb,Wn);
card_bpf =  filtfilt(B,A,double(card_dat));

% peak detection
card_rng = iqr(card_bpf); 
minHeight = 0.05*card_rng;

minDist=(60/110)*fs_phys; % 4.29.23 - 110 beats/min
                           
[pks,locs] = findpeaks(card_bpf,'minpeakheight',minHeight,'minpeakdistance',minDist);
maxtab_c = [];
maxtab_c(:,1) = locs; maxtab_c(:,2) = pks;
% extract cardiac trigger times and approximate heart rate
card_trig_samples = locs;
card_trig_times = card_trig_samples*dt_phys;
% ibi & "instantaneous" hr
IBI = (diff(card_trig_times));
HR = (1./diff(card_trig_times))*60; %bpm

% for a given IBI, will assign a heart rate value to halfway between the respective beats
t_ibi = 0.5*(card_trig_times(2:end) + card_trig_times(1:end-1));

% check peak detection 
% ------------------------------------------ %
if DISP
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    hold on
    plot(card_bpf);
    plot(maxtab_c(:,1),maxtab_c(:,2),'r.','markersize',10);
    legend('cardiac data (band-pass filt)','detected beats');
    xlabel('physio sample #');
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
    
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    g1 = subplot(3,1,1); hold on;
    plot(card_bpf); 
    plot(maxtab_c(:,1),maxtab_c(:,2),'r.','markersize',5);
    legend('cardiac data (band-pass filt)','detected beats');
    xlabel('physio sample #');
    % check heart rate as a function of time
    g2 = subplot(3,1,2); hold on;
    plot(card_trig_samples(1:end-1),HR,'b'); 
    ylabel('beats per min'); title('cardiac rate');
    hold on;
    plot(card_trig_samples(1:end-1),HR,'c.'); % +dots
    xlabel('physio sample #');
    linkaxes([g1,g2],'x');
    % IBI time series (by sample number - flag outliers)
    g3 = subplot(3,1,3); hold on;
    plot(card_trig_samples(1:end-1),IBI); 
    xlabel('physio sample #'); ylabel('IBI');
    drawnow;
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
    saveas(fig,[outfile_fig,'.fig'])
end

%%
% Haatef - manual artifact rejection of resp data
data = [];
data.label = {'RESP'};
data.trial{1} = resp_sync;
data.time{1} = time_axis;

if ~exist(outfile_o,'file')
    cfg = [];
    cfg = ft_databrowser(cfg,data);
    save(outfile_o,'cfg')
else
    c = load(outfile_o);
    cfg = c.cfg;
    if rv_edit_flag
        cfg = ft_databrowser(cfg,data);
        save(outfile_o,'cfg')
    end
end

disp('RESP artifacts: ')
art = cfg.artfctdef.visual.artifact; % nartifact-by-2 matrix of artifact start and end samples
disp(art)
art1 = art;
art1(:,1) = max(art(:,1)-round((1/dt_phys)/5),1); % extend start point to make sure to capture entire artifact

% convert start and end samples to indices
bad_ind0 = [];
for iart = 1:size(art,1)
    art0 = art1(iart,:);
    bad_ind0 = [bad_ind0,art0(1):art0(2)];
end
resp_bad_ind = unique(bad_ind0,'stable');

resp_sync_n = resp_sync;
resp_sync_n(resp_bad_ind) = NaN;

%%
% Haatef - artifact rejection and interpolation of IBI timecourse based on outlier detection
tf = isoutlier(IBI,'movmean',length(t_ibi),'ThresholdFactor',2.5);
ibi_bad_ind = find(tf);

vp = interp1(t_ibi(~tf),IBI(~tf),t_ibi(tf));
IBI_int = IBI;
IBI_int(tf) = vp;

if ismember(1,ibi_bad_ind)
    IBI_int(1) = IBI_int(2);
end
if ismember(length(IBI),ibi_bad_ind)
    IBI_int(end) = IBI_int(end-1);
end

if DISP
    fig = figure('Position',[50,50,1400,700]);
    subplot(3,1,1); hold on;
    plot(time_axis,card_bpf); 
    plot(time_axis(maxtab_c(:,1)),maxtab_c(:,2),'r.','markersize',5);
    legend('cardiac data (band-pass filt)','detected beats');
    xlim([time_axis(1),time_axis(end)])
    subplot(3,1,2)
    plot(t_ibi,IBI),hold on,plot(t_ibi(tf),IBI(tf),'*'),xlim([t_ibi(1),t_ibi(end)])
    xlim([time_axis(1),time_axis(end)])
    title('IBI')
    subplot(3,1,3)
    plot(t_ibi,IBI_int),hold on,plot(t_ibi(tf),IBI_int(tf),'*'),xlim([t_ibi(1),t_ibi(end)])
    xlim([time_axis(1),time_axis(end)])
    title('IBI (interpolated)')
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
    saveas(fig,[outfile_fig,'.fig'])
end

%%
% make RV, HR, pulse amplitude (PA) time courses, sampled at each fMRI volume (TR)
% ------------------------------------------ %
rv = [];
pa = [];
hr = [];
pa_bpf = [];
Twin = 6; % estimated based on 6-s window centered at each fMRI TR
t_fmri = (TR_s/2)+[0:TR_s:TR_s*nframes-TR_s]; % absolute times of each fMRI TR

for kk=1:nframes
    t = t_fmri(kk);
    
    % heart rate
    % ---------------------- %
    % get time bin centered at this TR
    t1 = max(0,t-Twin*0.5);
    t2 = min(TR_s*nframes,t+Twin*0.5);
    % find IBI's falling within this interval
    inds = intersect(find(t_ibi<=t2),find(t_ibi>=t1));
    
    hr(kk) = (60./median(IBI_int(inds)));
    hrv(kk) = sqrt(mean(diff(IBI_int(inds)).^2)); %rmssd

    % pulse amplitude
    % ---------------------- %
    % window (in samples)
    i1 = max(1,floor((t - Twin*0.5)/dt_phys)); 
    i2 = min(np, floor((t + Twin*0.5)/dt_phys));
    pa(kk) = std(card_dat(i1:i2));
    pa_bpf(kk) = std(card_bpf(i1:i2));
    
    
    % respiration variation
    % ---------------------- %
    iresp_sync = resp_sync_n(i1:i2);
    nan_percent = length(find(isnan(iresp_sync)))/length(iresp_sync);
    if nan_percent < nan_tol
        rv(kk) = nanstd(iresp_sync);
    else
        rv(kk) = NaN;
    end
end

rv = rv-nanmean(rv);
rv_bad_ind = find(isnan(rv));

%%
if DISP
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    hold on; set(gcf,'color','w');
    subplot(3,1,1);
    plot(hr); title('heart rate');
    ylim([40 100]);
    subplot(3,1,2);
    %plot(hrv); title('heart rate variability (rmssd)');
    plot(zscore(pa));  hold on; plot(zscore(pa_bpf),'color',0.7*[1 1 1]);
    title('pulse ox amplitude (gray=bpf)');
    subplot(3,1,3);
    plot(rv/nanstd(rv)); title('respiratory variation');
    if ~isempty(rv_bad_ind)
        hold on
        plot(rv_bad_ind,0,'*r')
    end
    xlabel('TR');
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
    
    % check rv for outliers
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    hold on; set(gcf,'color','w');
    subplot(2,1,1);
    plot(time_axis,resp_sync); title('Respiation');
    yval = get(gca,'ylim');
    if ~isempty(art1)
        hold on
        for iart = 1:size(art,1)
            art0 = art1(iart,:);
            patch([time_axis(art0),flip(time_axis(art0))],[yval(1),yval(1),yval(2),yval(2)],'r','FaceAlpha',0.25,'EdgeColor','none')
        end
    end
    xlabel('time');
    xlim([0,time_axis(end)])
    subplot(2,1,2);
    plot(t_fmri,rv/nanstd(rv)); title('respiratory variation');
    if ~isempty(rv_bad_ind)
        hold on
        plot(t_fmri(rv_bad_ind),0,'*r')
    end
    xlabel('time');
    xlim([0,time_axis(end)])
    
    nfig = nfig + 1;
    outfile_fig = [outfile_fig0,num2str(nfig)];
    saveas(fig,[outfile_fig,'.png'])
    saveas(fig,[outfile_fig,'.fig'])
end

%%
OUT_p = [];
OUT_p.IBI_raw = IBI;
OUT_p.IBI_int = IBI_int;
OUT_p.HR_raw = HR;
OUT_p.card_trig_times_s = card_trig_times; %sec
OUT_p.card_trig_samples = card_trig_samples;
OUT_p.card_dat = card_dat;
OUT_p.card_bpf = card_bpf;
OUT_p.card_pks = maxtab_c;
OUT_p.dt_phys = dt_phys;
OUT_p.resp_sync = resp_sync;
OUT_p.mr_sync = mr_sync;
OUT_p.resp_bad_ind = resp_bad_ind;
OUT_p.ibi_bad_ind = ibi_bad_ind;

REGS = [];
REGS.rv = rv(:);
REGS.hr = hr(:);
REGS.hrv = hrv(:);
REGS.pa = pa(:);
REGS.pa_bpf = pa_bpf(:);

save(outfile,'OUT_p','REGS')

end