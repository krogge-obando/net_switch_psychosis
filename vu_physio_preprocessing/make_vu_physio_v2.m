function [OUT_p,REGS] = make_vu_physio_v2(ppg_sync,resp_sync,mr_sync,fs_phys,TR_s,nframes,outfile,outfile_fig0,DISP)

% example code for preparing physiological data and forming HR, RV regressors
% catie 5/31/2022
% adapted from our preproc_physio.m 

%%% edited by Haatef Pourmotabbed - 3.26.2024
nan_tol = 0.1;

hr_outlier_flag = 1;

screenPos = get(0,'screensize');
nfig = 0;

dt_phys = 1/fs_phys;
time_axis = [0:dt_phys:length(resp_sync)*dt_phys-dt_phys];
np = length(resp_sync);

% absolute times of each fMRI TR
t_fmri = (TR_s/2)+[0:TR_s:TR_s*nframes-TR_s]; 

% view the data
if 0 % DISP
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    g1 = subplot(311); plot(mr_sync); title('MRI triggers');
    g2 = subplot(312); plot(ppg_sync); title('PPG (Cardiac)');
    g3 = subplot(313); plot(resp_sync); title('Respiation');
    linkaxes([g1 g2 g3],'x');
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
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
%[maxtab, mintab] = peakdet(card_bpf, 0.05*card_rng);
% card_trig_samples = maxtab(:,1);
minHeight = 0.05*card_rng;

% minDist = 100+(fs_phys/2); % 04.01.17
                           % note, may need to adjust these params
                           % for our data!!
minDist = (60/110)*fs_phys; % 4.29.23 - 110 beats/min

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
    % plot(maxtab_c(:,1),maxtab_c(:,2),'r.','markersize',20); % does well!
    plot(maxtab_c(:,1),maxtab_c(:,2),'r.','markersize',10);
    legend('cardiac data (band-pass filt)','detected beats');
    xlabel('physio sample #');
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
    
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
    % IBI time series (by sample number - flag outliers)
    g3 = subplot(3,1,3); hold on;
    plot(card_trig_samples(1:end-1),IBI); 
    xlabel('physio sample #'); ylabel('IBI');
    linkaxes([g1,g2,g3],'x');
    drawnow;
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
    saveas(fig,append(outfile_fig,'.fig'))
end

%%
% preproc resp data

% Haatef - automatic artifact rejection step to remove periods of resp sensor failure (Phillips MRI scanner resp belt)
[art_ind,tf_resp,dresp,zresp_movstd] = resp_find_sensor_artifacts(resp_sync,time_axis,dt_phys);

art_inds = vertcat(art_ind{:});
resp_bad_ind = unique(art_inds,'stable');

resp_sync_n = resp_sync;
resp_sync_n(resp_bad_ind) = NaN;

% interp missing values to mitigate edge effects near artifacts when filtering
% resp_n_interp = interp1(find(~isnan(resp_sync_n)),resp_sync_n(~isnan(resp_sync_n)),find(isnan(resp_sync_n)));
resp_n_interp = nanmean(resp_sync_n);
resp_good = resp_sync_n; resp_good(isnan(resp_sync_n)) = resp_n_interp;

resp_good_detrend = detrend(resp_good,3);
resp_good_hpf = robust_hpf(resp_good_detrend,0.01,fs_phys,20);
resp_good_bpf = lowpass(resp_good_hpf,2,fs_phys,'ImpulseResponse','iir');
resp_sync_bpf = nan([length(resp_sync),1]);
resp_sync_bpf(~isnan(resp_sync_n)) = resp_good_bpf(~isnan(resp_sync_n));

%%
% Haatef - estimate breathing rate and respiratory volume
% modified from PhysIO toolbox (Hilbert transform based method)

% TODO - mitigate edge effects near artifacts when lowpass filtering and computing Hilbert transform
% filling missing values with mean -> better for BR; interpolating missing values -> better for RV

% deal with amplitude normalization later
norm_factor = 1; % max(resp_sync_bpf)

resp_tmp = resp_sync_bpf/norm_factor;
resp_tmp(isnan(resp_sync_bpf)) = nanmean(resp_sync_bpf/norm_factor);
% resp_tmp = resp_good_bpf/max(resp_good_bpf);

verbose = []; verbose.level = 0;
if DISP
    verbose.level = 2; verbose.fig_handles = [];
end

[OUT_ds,OUT_ins,verbose] = tapas_physio_rvt_hilbert_hp(resp_tmp,time_axis,t_fmri,isnan(resp_sync_bpf),verbose);

iBR_hilbert = OUT_ins.fr_if*60; % convert from breaths/sec to breaths/min
iBR_n = nan([length(resp_sync_bpf),1]); iBR_n(~isnan(resp_sync_bpf)) = iBR_hilbert(~isnan(resp_sync_bpf));

iRV_hilbert = OUT_ins.fr_rv;
iRV_n = nan([length(resp_sync_bpf),1]); iRV_n(~isnan(resp_sync_bpf)) = iRV_hilbert(~isnan(resp_sync_bpf));

if DISP
    set(verbose.fig_handles(1),'Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7])
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(verbose.fig_handles(1),append(outfile_fig,'.png'))
    saveas(verbose.fig_handles(1),append(outfile_fig,'.fig'))
end

%%%% detect inspiration and expiration peaks
%{
verbose = []; verbose.level = 0;
[rvt, timeRpulseMax, timeRpulseMin, verbose] = tapas_physio_rvt_peaks_hp(resp_tmp,time_axis,t_fmri,verbose);
[~, iTimeRpulseMax] = ismember(timeRpulseMax,time_axis);
[~, iTimeRpulseMin] = ismember(timeRpulseMin,time_axis);

iri_bad_ind1 = [];
for iart = 1:length(art_ind)
    art_ind0 = art_ind{iart};
    iri_bad_ind0 = find(iTimeRpulseMax >= art_ind0(1) & iTimeRpulseMax <= art_ind0(end))';
    iri_bad_ind1 = [iri_bad_ind1; iri_bad_ind0];
end
iri_bad_ind = unique(iri_bad_ind1,'stable');

timeRpulseMax_n = timeRpulseMax; timeRpulseMax_n(iri_bad_ind) = NaN;
IRI_n = (diff(timeRpulseMax_n)); % inter respiration (breath) interval
t_iri = 0.5*(timeRpulseMax(2:end) + timeRpulseMax(1:end-1));
sBR_n = 60./IRI_n;
    
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    g1 = subplot(2,1,1); hold on;
    hold on
    plot(time_axis,resp_tmp);
    plot(timeRpulseMax,resp_tmp(iTimeRpulseMax),'r.','markersize',10);
    plot(timeRpulseMin,resp_tmp(iTimeRpulseMin),'b.','markersize',10);
    legend('resp data (band-pass filt)','detected inhale peaks','detected exhale peaks');
    xlabel('physio sample #');
    g2 = subplot(2,1,2); hold on;
    plot(timeRpulseMax(1:end-1),IRI_n); 
    xlabel('physio sample #'); ylabel('IBI');
    linkaxes([g1,g2],'x');
    drawnow;

    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    plot(time_axis,iBR_n), hold on
    plot(t_iri,sBR_n)
    legend({'BR (hilbert)','BR (peaks)'})
    linkaxes([g1,g2],'x');
    drawnow;
%}

%%
% Haatef - artifact rejection (heart rate)

if hr_outlier_flag && ~isempty(t_ibi)
    % tf1 - global outliers, tf2 - local outliers
    tf1 = isoutlier(IBI,'movmean',length(t_ibi),'ThresholdFactor',3);
    tf2 = isoutlier(IBI,'movmedian',100,'ThresholdFactor',4); % 100,4 200,3.5 50,4
    tf = tf1 | tf2;
    % tf = tf1;
    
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
        g1 = subplot(3,1,1); hold on;
        plot(time_axis,card_bpf);
        plot(time_axis(maxtab_c(:,1)),maxtab_c(:,2),'r.','markersize',5);
        legend('cardiac data (band-pass filt)','detected beats');
        xlim([time_axis(1),time_axis(end)])
        g2 = subplot(3,1,2);
        plot(t_ibi,IBI); hold on,plot(t_ibi(tf),IBI(tf),'*'),xlim([t_ibi(1),t_ibi(end)]);
        xlim([time_axis(1),time_axis(end)])
        title('IBI')
        g3 = subplot(3,1,3);
        plot(t_ibi,IBI_int); hold on,plot(t_ibi(tf),IBI_int(tf),'*'),xlim([t_ibi(1),t_ibi(end)]);
        xlim([time_axis(1),time_axis(end)])
        title('IBI (interpolated)')
        linkaxes([g1,g2,g3],'x');
        
        ofig = nfig;
        outfile_fig = append(outfile_fig0,num2str(ofig),'_5');
        saveas(fig,append(outfile_fig,'.png'))
        saveas(fig,append(outfile_fig,'.fig'))
    end
    
else
    ibi_bad_ind = [];
    IBI_int = IBI;
end

%%
% make BR, RV, PWA, HR, HRV time courses, sampled at each fMRI volume (TR)
% ------------------------------------------ %
br = [];
rv = [];
rv_hilbert = [];

pa = [];
pa_bpf = [];
hr = [];
hrv = [];

Twin = 6; % estimated based on 6-s window centered at each fMRI TR

for kk = 1:nframes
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
    
    
    % respiration variation (std)
    % ---------------------- %
    iresp_sync = resp_sync_bpf(i1:i2);
    nan_percent = length(find(isnan(iresp_sync)))/length(iresp_sync);
    if nan_percent < nan_tol
        rv(kk) = nanstd(iresp_sync);
    else
        rv(kk) = NaN;
    end
    
    % respiration variation (Hilbert)
    % ---------------------- %
    i_iRV = iRV_n(i1:i2);
    nan_percent = length(find(isnan(i_iRV)))/length(i_iRV);
    if nan_percent < nan_tol
        rv_hilbert(kk) = nanmean(i_iRV);
    else
        rv_hilbert(kk) = NaN;
    end
    
    % breathing rate (Hilbert)
    % ---------------------- %
    i_iBR = iBR_n(i1:i2);
    nan_percent = length(find(isnan(i_iBR)))/length(i_iBR);
    if nan_percent < nan_tol
        br(kk) = nanmean(i_iBR);
    else
        br(kk) = NaN;
    end
    
end

%%% deal with amplitude normalization later
% rv = rv-nanmean(rv);
% rv_hilbert = rv_hilbert-nanmean(rv_hilbert);

rv_bad_ind = find(isnan(rv)); % same as br_bad_ind

%%
if DISP
    fig = figure('Position',[50,50,screenPos(3)*0.85,screenPos(4)*0.85]);
    hold on; set(gcf,'color','w');
    g1 = subplot(5,1,1);
    plot(hr); title('heart rate');
    ylim([40 100]);
    g2 = subplot(5,1,2);
    plot(hrv); title('heart rate variability (rmssd)');
    g3 = subplot(5,1,3);
    plot(zscore(pa));  hold on; plot(zscore(pa_bpf),'color',0.7*[1 1 1]);
    title('pulse ox amplitude (gray=bpf)');
    g4 = subplot(5,1,4);
    plot(nan_zscore(rv_hilbert))
    title('respiratory variation (Hilbert)');
    if ~isempty(rv_bad_ind)
        hold on
        plot(rv_bad_ind,0,'*r')
    end
    g5 = subplot(5,1,5);
    plot(br); title('breathing rate [breaths/min]');
    if ~isempty(rv_bad_ind)
        hold on
        plot(rv_bad_ind,nanmean(br),'*r')
    end
    xlabel('TR')
    linkaxes([g1 g2 g3 g5],'x')
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
    
    % check rv for outliers
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    hold on; set(gcf,'color','w');
    g1 = subplot(3,1,1);
    plot(time_axis,resp_sync); title('Respiration');
    yval = get(gca,'ylim');
    if ~isempty(art_ind)
        hold on
        for iart = 1:size(art_ind,1)
            art_ind0 = art_ind{iart};
            art0 = [art_ind0(1),art_ind0(end)];
            patch([time_axis(art0),flip(time_axis(art0))],[yval(1),yval(1),yval(2),yval(2)],'r','FaceAlpha',0.25,'EdgeColor','none')
        end
    end
    xlabel('time');
    xlim([0,time_axis(end)])
    g2 = subplot(3,1,2);
    plot(t_fmri,nan_zscore(rv)); title('respiratory variation'); hold on
    plot(t_fmri,nan_zscore(rv_hilbert))
    if ~isempty(rv_bad_ind)
        hold on
        plot(t_fmri(rv_bad_ind),0,'*r')
    end
    xlabel('time');
    xlim([0,time_axis(end)])
    legend({'RV (std)','RV (Hilbert)'})
    g3 = subplot(3,1,3);
    plot(t_fmri,br); title('breathing rate [breaths/min]');
    if ~isempty(rv_bad_ind)
        hold on
        plot(t_fmri(rv_bad_ind),nanmean(br),'*r')
    end
    xlabel('time');
    xlim([0,time_axis(end)])
    linkaxes([g1 g2 g3],'x')
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
    saveas(fig,append(outfile_fig,'.fig'))
    
    % check HR and HRV
    fig = figure('Position',[50,100,screenPos(3)*0.85,screenPos(4)*0.7]);
    hold on; set(gcf,'color','w');
    g1 = subplot(3,1,1);
    plot(time_axis,card_bpf); hold on,
    plot(time_axis(maxtab_c(:,1)),maxtab_c(:,2),'r.','markersize',5);
    legend('cardiac data (band-pass filt)','detected beats');
    xlabel('time');
    xlim([0,time_axis(end)])
    
    g2 = subplot(3,1,2);
    plot(t_fmri,hr); title('heart rate'); hold on
    xlabel('time');
    xlim([0,time_axis(end)]), ylim([40,100])
    
    g3 = subplot(3,1,3);
    plot(t_fmri,hrv); title('heart rate variability (rmssd)');
    xlabel('time');
    xlim([0,time_axis(end)])
    linkaxes([g1 g2 g3],'x')
    
    nfig = nfig + 1;
    outfile_fig = append(outfile_fig0,num2str(nfig));
    saveas(fig,append(outfile_fig,'.png'))
    saveas(fig,append(outfile_fig,'.fig'))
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

OUT_p.resp_sync = resp_sync;
OUT_p.resp_sync_bpf = resp_sync_bpf;
OUT_p.iRV = iRV_hilbert;
OUT_p.iBR = iBR_hilbert;

OUT_p.dt_phys = dt_phys;
OUT_p.mr_sync = mr_sync;

OUT_p.resp_bad_ind = resp_bad_ind;
OUT_p.ibi_bad_ind = ibi_bad_ind;

REGS = [];
REGS.rv = rv(:);
REGS.rv_hilbert = rv_hilbert(:);
REGS.br = br(:);
REGS.hr = hr(:);
REGS.hrv = hrv(:);
REGS.pa = pa(:);
REGS.pa_bpf = pa_bpf(:);

save(outfile,'OUT_p','REGS')

end