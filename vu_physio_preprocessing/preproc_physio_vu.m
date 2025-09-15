
% script to preprocess physiological signals (resp and PPG) and extract RV and HR regressors
% eegfmri_vu dataset (Philips sensors)
% Philips respiratory data is contaminated with dropout periods (need to mark and exclude from RV computation)

clear,clc

% get and set file paths

workspace_path = "/Users/roggeokk/Desktop/Projects/Net-flex-psychosis/";

physio_script_path = fullfile(workspace_path,'codes','vu_physio_preprocessing');

script_path = physio_script_path;

addpath(genpath(physio_script_path))


%%
% define input data locations
indir_root_root = workspace_path;
indir_root = fullfile(indir_root_root,'proc');
indir = fullfile(indir_root,'aligned_physio');

% define output data locations
outdir = fullfile(indir_root,'physio_proc_data');
outdir_fig = fullfile(outdir,'Figures');
if ~exist(outdir,'dir'),mkdir(outdir),end
if ~exist(outdir_fig,'dir'),mkdir(outdir_fig),end

%%
% get list of subjects
csv_infile = fullfile(workspace_path,'raw','BAIS','BAIS_subject_ID_rest1_list.csv');
csv_tab = readtable(csv_infile);
subjid_list = csv_tab.('SubID');
sessid_list = csv_tab.('scan');

physio_flist = fullfile(indir,strcat(subjid_list,'-',sessid_list,'-aligned_physio.mat'));

% parameters for eegfmri_vu fMRI sessions:
TR_s = 1.3; % repetition time (sec)
nframes = 360; % number of volumes per session

%%
% run physio processing

% select subjects to process
sel_ind = 1:length(physio_flist);

physio_flist1 = physio_flist(sel_ind);
subjid_list1 = subjid_list(sel_ind);
sessid_list1 = sessid_list(sel_ind);
nsubj = length(physio_flist1);

outfile_all = {};
for isubj = 1:length(physio_flist)
    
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
    
    outfile = fullfile(outdir,[idtag,'-','physOUT.mat']);
    outfile_fig0 = fullfile(outdir_fig,[idtag,'-','phys_fig']);
    
    try
        if ~exist(outfile,'file')
            % load raw, aligned physio data
            phys_struc = load(phys_fname);
            ppg_sync = phys_struc.physio_raw.ppg_sync;
            resp_sync = phys_struc.physio_raw.resp_sync;
            mr_sync = phys_struc.physio_raw.mr_sync;
            fs_phys = phys_struc.physio_raw.Fs;
            
            % function to preprocess physio and compute HR and RV regressors
            [OUT_p,REGS] = make_vu_physio_v2(ppg_sync,resp_sync',mr_sync,fs_`phys,TR_s,nframes,outfile,outfile_fig0,1);
            close all
        else
            S = load(outfile);
            OUT_p = S.OUT_p;
            REGS = S.REGS;
        end
        
        [~,f] = fileparts(outfile);
        outfile_all(isubj,1) = {f};
    catch e
        warning(['Error processing file: ',phys_fname])
        outfile_all(isubj,1) = {[]};
    end
    
end
