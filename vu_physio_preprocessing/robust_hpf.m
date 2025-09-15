function sig_hpf = robust_hpf(sig_in,hpf,fs,filtorder)

% high pass filter signal while padding to avoid edge artifacts
% useful if cutoff frequency is very low (e.g., 0.01 Hz)
% spm_filter is a good alternative
% filtorder = 20

% Author: Haatef Pourmotabbed

DF = designfilt('highpassiir','FilterOrder',filtorder,'HalfPowerFrequency',hpf,'SampleRate',fs);

n_pad = ceil(4*(1/hpf)*fs);
padding_window = window(@blackmanharris, 2*n_pad + 1);
sig_padded = padarray(sig_in,n_pad,'symmetric');
sig_padded(1:n_pad,:) = padding_window(1:n_pad) .* sig_padded(1:n_pad,:);
sig_padded(end-n_pad+1:end,:) = padding_window(end-n_pad+1:end) .* sig_padded(end-n_pad+1:end,:);
sig_hpf_padded = filtfilt(DF,sig_padded);
sig_hpf = sig_hpf_padded(n_pad+1:end-n_pad,:);

end

