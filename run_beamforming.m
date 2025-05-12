% close all;
clear;
fc = 28e9;
lambda = physconst('LightSpeed')/fc;
d = lambda/2;
fs = 250e6;
ula = phased.ULA('NumElements',4,'ElementSpacing',d);
IF = 0;

p = pattern(ula,fc,-90:0.5:90, 0,'Type', 'directivity','CoordinateSystem','polar');
num_elements = 4;
reference_ant = 1;
data_dir = fullfile(fileparts(mfilename('fullpath')), 'data');
sig_temp = load(fullfile(data_dir, 'phase_cal', '0.mat'), 'rawData');
sig = (sig_temp.rawData);
% sig = hilbert(sig);
% sig = demodulate_to_baseband(sig, IF, fs);

t = (1:1:length(sig(:,1)))*1/fs;

figure;
plot(t,real(sig(:,:)));
legend('1','2','3','4');
xlabel('time (sec)');
ylabel('Amp (V)');
axis tight
grid on;
ft1 = fft(sig(:,1));
% ft1(floor(end/2+1):end) = 0;
sig(:,1) = ifft(ft1);
plot(linspace(-fs/(2*1e6),fs/(2*1e6),length(sig(:,1))),medfilt1(db(abs(fftshift(fft(sig(:,:))))),400));
xlabel('freq (MHz)');
ylabel('|FFT|');
xlim([-100, 100]);
ylim([70, 120]);
% axis tight
grid on;

%%
% Use CW signal at IF freq to estimate phase pattern
max_aperature = 60;
scanning_resolution = 5;
interpulation_resolution = 1;
IF_sig = -30e6;
BW = 1e6;
x = -max_aperature:scanning_resolution:max_aperature;
calibration_w = zeros(num_elements,length(x));
clear meas_mat
for k=1:length(x)
    sig = [];
    k
    sig_temp = load(fullfile(data_dir, 'phase_cal', [num2str(x(k)) '.mat']));
    sig = [sig.' (sig_temp.rawData).'].';
%     sig = sig);
%     sig = demodulate_to_baseband(sig, IF_sig, fs);
    for ch=1:4
        % Frequency domain optimal filtering
        N = length(sig(:,ch));
        TX_FFT = fftshift(fft(sig(:,ch)));

        % Design a rectangular filter in the frequency domain
        freq_axis = linspace(-fs/2, fs/2-fs/N, N);
        rect_filter = abs(freq_axis) <= 35e6;

        % Apply the filter
        TX_FFT_filtered = TX_FFT .* (rect_filter.');
%         TX_FFT_filtered = ifftshift(TX_FFT_filtered);


        % Convert back to time domain
        sig(:,ch) = ifft(ifftshift(TX_FFT_filtered));
        drawnow
%         pause(0.1)
    end
    plot(linspace(-fs/(2*1e6),fs/(2*1e6),length(sig(:,1))),medfilt1(db(abs(fftshift(fft(sig(:,:))))),1));
    meas_mat(:,:,k) = sig;
    drawnow
end
%%
iterpulation_axis = -max_aperature:interpulation_resolution:max_aperature;
[meas_mat_iqcomp, steering_correction, angle_claibration_src, angle_claibration_intrp, ACD_params_out_mat, IQ_delay_mat, phase_mat, alpha_mat] = ...
    phase_pattern_generator_IQ_comp(meas_mat,max_aperature,scanning_resolution,...
    interpulation_resolution,num_elements,lambda,d, ...
    5, 1, fs, IF_sig, BW, [], zeros(4,25));
%%
iterpulation_axis = -max_aperature:interpulation_resolution:max_aperature;
[steering_correction, angle_claibration_src, angle_claibration_intrp] = phase_pattern_generator((meas_mat),max_aperature,scanning_resolution,...
    interpulation_resolution,num_elements,lambda,d);
%% plot patterns
figure(6);
hold on
plot(iterpulation_axis,angle_claibration_intrp,LineStyle="-", LineWidth=3);
title('Phase Pattern');
xlabel('DOA (deg)');
ylabel('Phase (deg)');
legend('Ant 1','Ant 2','Ant 3','Ant 4', Location='nw');
set(gca, fontsize=15);
grid on;
%%
norm_sig = zeros(num_elements, length(x));
for k=1:length(x)
    sig = meas_mat_iqcomp(:,:,k);
%     norm_sig(:,k) = 10*log10((vecnorm(sig/2).^2/(50*length(sig(:,1)))));
    norm_sig(:,k) = 10*log10(std(sig));
end
norm_sig_pow = 10.^(norm_sig/10);
iterpulation_axis = (-max_aperature:interpulation_resolution:max_aperature);
pow_claibration_src = norm_sig_pow;
pow_claibration_intrp(:,1) = spline(-60:scanning_resolution:60,pow_claibration_src(1,:), iterpulation_axis);
pow_claibration_intrp(:,2) = spline(-60:scanning_resolution:60,pow_claibration_src(2,:), iterpulation_axis);
pow_claibration_intrp(:,3) = spline(-60:scanning_resolution:60,pow_claibration_src(3,:), iterpulation_axis);
pow_claibration_intrp(:,4) = spline(-60:scanning_resolution:60,pow_claibration_src(4,:), iterpulation_axis);
pow_claibration_intrp = pow_claibration_intrp/(pow_claibration_src(1,7));
figure(8);
hold on;
plot(iterpulation_axis,db(pow_claibration_intrp)/2,LineStyle="-", LineWidth=3);
% plot(iterpulation_axis,pow_new,LineStyle="--", LineWidth=3);
title('Power Pattern');
xlabel('DOA (deg)');
ylabel('Power (dBm)');
legend('Ant 1','Ant 2','Ant 3','Ant 4', Location='nw');
set(gca, fontsize=15)
grid on;

%% test on different measurmetns (SINGEL + INTERFERER)
max_peak=2;
sig_desired = [];
sample_range = 4;
time_res = 1;
intrf = [];
filt_size = 6;
sig_temp = load(fullfile(data_dir, 'diff_if_sig_1_1v_int1_50_12dbm_int2_m50_1v_ofdms20.mat'), 'saveFile');
sig = [];
for k=20:20
    sig = [sig.' (sig_temp.saveFile(k).raw).'].';
end
% sig = flip(sig, 2);
% sig = conj(sig);
BW = 40e6;
%     sig = demodulate_to_baseband(sig, -50e6, fs);
    for ch=1:4
        % Frequency domain optimal filtering
        N = length(sig(:,ch));
        TX_FFT = fftshift(fft(sig(:,ch)));

        % Design a rectangular filter in the frequency domain
        freq_axis = linspace(-fs/2, fs/2-fs/N, N);
        rect_filter = abs(freq_axis) <= (100e6);
%         rect_filter = (freq_axis) <= (-60e6);

        % Apply the filter
        TX_FFT_filtered = TX_FFT .* (rect_filter.');
%         TX_FFT_filtered = ifftshift(TX_FFT_filtered);


        % Convert back to time domain
        sig(:,ch) = ifft(ifftshift(TX_FFT_filtered));
    end
sig_wo_comp=sig;
% ss_1 = q.w_opt_diff_if_sig_m40_1v_int_10_12dbm_ofdms20.
ss_1 = 8e-11;
ss_2 = 2e-10;
ss_3 = 5e-11;
[sig(:,1), w_opt1, w_opt_vec1] = adaptiveIQCompensation(sig_wo_comp(:,1),eye(filt_size)*ss_1,   zeros(filt_size, 1));
[sig(:,2), w_opt2, w_opt_vec2] = adaptiveIQCompensation(sig_wo_comp(:,2),eye(filt_size)*ss_1,   zeros(filt_size, 1));
[sig(:,3), w_opt3, w_opt_vec3] = adaptiveIQCompensation(sig_wo_comp(:,3),eye(filt_size)*ss_1,   zeros(filt_size, 1));
[sig(:,4), w_opt4, w_opt_vec4] = adaptiveIQCompensation(sig_wo_comp(:,4),eye(filt_size)*ss_1,   zeros(filt_size, 1));
[sig(:,1), w_opt1, w_opt_vec1] = adaptiveIQCompensation(sig_wo_comp(:,1),eye(filt_size)*ss_2,  w_opt1);
[sig(:,2), w_opt2, w_opt_vec2] = adaptiveIQCompensation(sig_wo_comp(:,2),eye(filt_size)*ss_2,  w_opt2);
[sig(:,3), w_opt3, w_opt_vec3] = adaptiveIQCompensation(sig_wo_comp(:,3),eye(filt_size)*ss_2,  w_opt3);
[sig(:,4), w_opt4, w_opt_vec4] = adaptiveIQCompensation(sig_wo_comp(:,4),eye(filt_size)*ss_2,  w_opt4);
[sig(:,1), w_opt1, w_opt_vec1] = adaptiveIQCompensation(sig_wo_comp(:,1),eye(filt_size)*ss_3,  w_opt1);
[sig(:,2), w_opt2, w_opt_vec2] = adaptiveIQCompensation(sig_wo_comp(:,2),eye(filt_size)*ss_3,  w_opt2);
[sig(:,3), w_opt3, w_opt_vec3] = adaptiveIQCompensation(sig_wo_comp(:,3),eye(filt_size)*ss_3,  w_opt3);
[sig(:,4), w_opt4, w_opt_vec4] = adaptiveIQCompensation(sig_wo_comp(:,4),eye(filt_size)*ss_3,  w_opt4);

%%
% mvdr
% sig = q.w_opt_diff_if_sig_m40_1v_int_10_12dbm_ofdms20.sig_WIQC_WOGPC_WOBF;
sig_final = sig/sqrt(length(sig));
% sig_final = sig_wo_comp/sqrt(length(sig));
Rx = sig_final'*sig_final;    %Data covarivance matrix
Rx_Inv = Rx^(-1);           %Inverse of covariance matrix
scan_axis = -max_aperature:max_aperature;
A = zeros(num_elements,1);
for t=1:length(scan_axis)
    A = exp(-1j*pi*(0:num_elements-1)'*sind(scan_axis(t)));
    A_fixed = A.*steering_correction(t,:)';
    sig_final_fixed = sig./(pow_claibration_intrp(t, :));
    Rx_fixed = sig_final_fixed'*sig_final_fixed;    %Data covarivance matrix
    Rx_Inv_fixed = Rx_fixed^(-1);           %Inverse of covariance matrix
    B_fixed = A_fixed'*(Rx_fixed\A_fixed);
    B = A'*(Rx\A);
    yspec(t) = 10*log10(abs(1/B));
    yspec_fixed(t) = 10*log10(abs(1/B_fixed));
end
[~,ind] = findpeaks(yspec);
ang = scan_axis(ind);
[~,ind] = findpeaks(yspec_fixed);
ang_fixed = scan_axis(ind);
% sig_correction = steering_correction(ind(max_peak),:);
sig_correction = steering_correction(find(scan_axis==2),:);
pow_correction = (pow_claibration_intrp(find(scan_axis==2), :));
%
%
% estimator = phased.MVDREstimator2D('SensorArray',ula, 'AzimuthScanAngles',scan_axis,...
%             'ElevationScanAngles',0, 'OperatingFrequency',fc, 'NumSignals', 2);
% [yspec_mvdr] = estimator(sig_final);
% min_ref_pic = min(yspec_fixed);
figure(40);
hold on;
plot(scan_axis, yspec-min(yspec), LineWidth=2);
plot(scan_axis, yspec_fixed-min(yspec_fixed),LineWidth=2);
% plot(scan_axis, yspec_mvdr,LineWidth=2);

legend('Distorted W IQ COMP', 'Fixed W IQ COMP', 'Distorted WO IQ COMP', ...
    'Fixed WO IQ COMP');
ylabel('P_{MVDR} (dB)');
xlabel('\theta (Deg)');
set(gca, fontsize=16)
grid on
sig_final_tmp = sig_final;
intrf_tmp =   intrf;
sig_tmp = sig;
%% Use PC Beamformer (for the case of SINR < ~10 dB + High SNR)
sig_final = conj(sig_correction).*sig_final_tmp./pow_correction;
% sig_final = sig_final_tmp;
% sig_final = sig_final_tmp./pow_correction;
% intrf = conj(sig_correction).*intrf_tmp;
% sig_final = conj(sig_correction).*sig_tmp;
%
% sig_final = sig_final_tmp;
% intrf = intrf_tmp;
% sig = sig_tmp;
R = cov(sig_final);
npc = 3;
src_angle = 2;
intrf_angle = 50;
%

[w, R_r] = pc_beamformer_dev(R, npc, num_elements, src_angle);

w = (w)/norm(w)*2;

figure(80);
hold on;
p = pattern(ula,fc,scan_axis,0,...
    'Weights',w.','CoordinateSystem','rectangular',...
    'Type','directivity');
plot(scan_axis, p-max(p)+db(2), LineWidth=2);
% plot(-60:60, bp1, LineWidth=2);
% plot(-60:60, bp2, LineWidth=2);
% plot(-60:60, bp3, LineWidth=2);
% plot(-60:60, bp4, LineWidth=2);

sig_gain = pattern(ula,fc,src_angle,0,...
    'Weights',w.','CoordinateSystem','rectangular',...
    'Type','directivity');
intrf_gain = pattern(ula,fc,intrf_angle,0,...
    'Weights',w.','CoordinateSystem','rectangular',...
    'Type','directivity');
iso = sig_gain - intrf_gain;
xline(src_angle,  Color='green', LineWidth=2);
xline(intrf_angle, Color='red', LineWidth=2);
sig_final_bf = conj(w*sig_final');
% sig_bf = conj(w*sig');
% intrf_bf = conj(w*intrf');
xlim([-90,90]);
% title(['PC Beamformer ', ' SNR = ', num2str(0), ' dB, ', 'iso = ', num2str(iso, 3 ), ' dB']);
grid on;
axis tight;
ylabel('Directivity (dBi)');
xlabel('\theta^\circ');
set(gca, "FontSize",16)
% hold off;

% %% plot signal after BF
fsize=16;
figure(12);
hold on;

sig_final_bf_ref = medfilt1(db(abs(fftshift(fft((sig_final_bf))))), 1500);
sig_final_bf_ref = sig_final_bf_ref(end-15000);
sig_final_ref = medfilt1(db(mean(abs(fftshift(fft((sig_final)))),2)), 1500);
sig_final_ref = sig_final_ref(end-15000);
sig_wo_comp_ref = medfilt1(db(mean(abs(fftshift(fft((sig_wo_comp)))),2)), 1500);
sig_wo_comp_ref = sig_wo_comp_ref(end-15000);
% sig_final_bf = loaded.w_opt_diff_if_sig_m40_1v_int_10_12dbm_ofdms20.sig_WIQC_WGPC_WBF;

plot(linspace(-fs/(2*1e6),fs/(2*1e6),length(sig(:,1))),medfilt1(db(abs(fftshift(fft((sig_final_bf))))), 200)-sig_final_bf_ref+1, LineWidth=2);
plot(linspace(-fs/(2*1e6),fs/(2*1e6),length(sig(:,1))),medfilt1(db(mean(abs(fftshift(fft((sig_final)))),2)), 200)-sig_final_ref, LineWidth=2);
plot(linspace(-fs/(2*1e6),fs/(2*1e6),length(sig(:,1))),medfilt1(db(mean(abs(fftshift(fft((sig_wo_comp)))),2)), 200)-sig_wo_comp_ref, LineWidth=2);
% sig_final_bf=loaded.w_opt_diff_if_sig_m40_1v_int_10_12dbm_ofdms20.sig_WIQC_WGPC_WBF;
xlim([-100,100]);
ylim([-10, 50]);
% legend('ch4 train comp', 'ch4 test comp', 'ch4 train', 'ch4 test');
% legend( 'BF WO correction', 'WO BF (mean channel)','BF WO correction');
% legend( 'PC - BF', 'WO - BF','WO BF (mean channel)');
legend( 'PC - BF W G/P correction W IQ comp', 'WO BF W IQ comp', 'WO - BF WO IQ comp', 'PC - BF WO G/P correction W IQ comp', 'WO BF W IQ comp', 'PC - BF W G/P correction WO IQ comp');


xlabel('Frequency (MHz)')
ylabel('Power (dBm/Hz)')
set(gca, "FontSize", fsize)
grid on;
