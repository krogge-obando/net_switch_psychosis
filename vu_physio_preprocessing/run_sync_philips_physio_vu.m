
% script to synchronize physiological signals (resp and PPG) to fMRI
% eegfmri_vu dataset (Philips sensors)

%%%% !!!!!! make sure you are using NEW Philips version (fs_phys = 496 Hz)
%%%% OLD Philips version has fs_phys = 500 Hz

clear,clc

% get and set file paths

workspace_path = "/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/";

physio_script_path = fullfile(workspace_path,'codes','vu_physio_preprocessing');

script_path = physio_script_path;

addpath(genpath(physio_script_path))

%%
% define input data locations
indir_root_root = workspace_path;
indir_root = fullfile(indir_root_root,'raw','BAIS');
indir = fullfile(indir_root,'physio_renamed');

% define output data locations
outdir = fullfile(workspace_path,'proc','aligned_physio');
if ~exist(outdir,'dir'),mkdir(outdir),end

%%
% get list of subjects
csv_infile = fullfile(workspace_path,'raw','BAIS','BAIS_subject_ID_list.csv');
csv_tab = readtable(csv_infile);
subjid_list = csv_tab.('SubID');
sessid_list = csv_tab.('scan');
physio_flist = fullfile(indir,strcat(subjid_list,'-',sessid_list,'-physio.log'));

% parameters for eegfmri_vu fMRI sessions:
TR_s = 1.3; % repetition time (sec)
nframes = 360; % number of volumes per session
fs_phys = 500; % physio signal sampling rate (NEW Philips version)

%%
% run synchronization

% select subjects to process
sel_ind = 1:length(physio_flist);

physio_flist1 = physio_flist(sel_ind);
subjid_list1 = subjid_list(sel_ind);
sessid_list1 = sessid_list(sel_ind);
nsubj = length(physio_flist1);

outfile_all = {};
for isubj = 1:nsubj
    
    phys_fname = physio_flist1{isubj};
    
    disp([num2str(isubj),'/',num2str(nsubj)])
    disp(phys_fname)
    
    subjid = subjid_list1{isubj};
    sessid = sessid_list1{isubj};
    idtag = [subjid,'-',sessid];
    
    if ~exist(phys_fname,'file')
        warning(['File does not exist: ',phys_fname])
        outfile_all(isubj,1) = {[]};
        continue
    end
    
    outfile = fullfile(outdir,[idtag,'-','aligned_physio.mat']);
    try
        if ~exist(outfile,'file')
            % extract channels of interest and truncate to the start/end of fMRI scan
            % -------------------- %
            % ppg is chann 5, resp is chann 6, mr trig is channel 8
            ppg_sync = phys_filt_sync_ricor(phys_fname, 5, TR_s, nframes);
            resp_sync = phys_filt_sync_ricor(phys_fname, 6, TR_s, nframes);
            mr_sync = phys_filt_sync_ricor(phys_fname, 8, TR_s, nframes);
            
            physio_raw = [];
            physio_raw.ppg_sync = ppg_sync;
            physio_raw.resp_sync = resp_sync;
            physio_raw.mr_sync = mr_sync;
            physio_raw.Fs = fs_phys;
            
            save(outfile,'physio_raw')
        end
        
        [~,f] = fileparts(outfile);
        outfile_all(isubj,1) = {f};
    catch e
        warning(['Error processing file: ',phys_fname])
        outfile_all(isubj,1) = {[]};
    end
    
end
