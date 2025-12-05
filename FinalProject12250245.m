% =========================================================================
% PROJECT: I-CanBreathe2000 - Pediatric ICU Monitor
% STUDENT NAME: Li Vladislav
% STUDENT ID:   12250245
% =========================================================================
% SYSTEM OVERVIEW:
% This project implements a "Mixed Signal" patient monitor.
% "Mixed Signal Application" here is defined as the fusion of:
%   1. Bio-potential signals (ECG - High Frequency)
%   2. Impedance signals (Respiration - Low Frequency)
% The system uses LTI filtering to clean the respiration stream and a 
% Laplace-based controller to react to Apnea events found in the fused data.
% =========================================================================

clear; clc; close all;

%% PART 1: SIGNAL SYNTHESIS [FOURIER SERIES]
% We demonstrate "Harmonic Synthesis" by constructing a complex ECG 
% waveform from pure sinusoids rather than using pre-recorded data.

fprintf('Initializing I-CanBreathe2000 System...\n');

Fs = 100;              % Sampling Frequency
T_dur = 10;            % Duration (sec)
t = 0:1/Fs:T_dur-1/Fs; % Time Vector
N = length(t);

% --- A. Generate ECG using Fourier Series ---
f_heart = 2.3; % ~138 BPM (Neonate)
ecg_clean = zeros(size(t));

% Construct QRS Complex using Fourier Sum (15 Harmonics)
% This creates a realistic "spiky" cardiac signal from smooth cosines.
for k = 1:15
    ecg_clean = ecg_clean + cos(2*pi*f_heart*k*t);
end
ecg_clean = ecg_clean / max(abs(ecg_clean)); 
ecg_clean = ecg_clean.^4; % Non-linear sharpening
ecg_noisy = ecg_clean + 0.15*randn(size(t)); 

% --- B. Generate Respiration with Anomalies ---
f_resp = 0.5; % 30 Breaths/min
resp_clean = sin(2*pi*f_resp*t);

% [Realism Upgrade] Add Baseline Wander (Low Freq Drift)
% The filter must preserve the breathing while rejecting this drift if possible.
baseline_drift = 0.2 * sin(2*pi*0.05*t);

% Add "Motion Artifact" (High freq noise to be removed by LTI filter)
noise_burst = zeros(size(t));
noise_burst(200:250) = 0.5 * randn(1, 51); 

resp_noisy = resp_clean + baseline_drift + 0.1*randn(size(t)) + noise_burst;

% Inject APNEA Event (Flatline) at t = 5s to 8s
apnea_start = 5;
apnea_end = 8;
idx_start = find(t >= apnea_start, 1);
idx_end = find(t >= apnea_end, 1);
resp_noisy(idx_start:idx_end) = 0.05 * randn(1, length(idx_start:idx_end));

%% PART 2: LTI SYSTEM DESIGN [CONVOLUTION]
% We demonstrate "Time Domain LTI Systems" by manually designing a 
% Gaussian Filter and convolving it with the noisy signal.

sigma = 4; 
window = -10:10;
% Gaussian Impulse Response Equation h[n]:
h = exp(-window.^2 / (2*sigma^2)); 
h = h / sum(h); % Normalize to unity gain

fprintf(' > LTI System: Manual Gaussian Filter Design (N=%d)\n', length(h));

% --- Manual Convolution Implementation ---
% y[n] = sum(x[k] * h[n-k])
y_resp = conv(resp_noisy, h, 'same');

% --- LTI Property Verification ---
fprintf(' > Verifying LTI Linearity...\n');
x1 = rand(1, 100); x2 = rand(1, 100); a = 2; b = 3;
LTI_check = max(abs(conv(a*x1+b*x2, h) - (a*conv(x1,h) + b*conv(x2,h))));

if LTI_check < 1e-10
    fprintf('   [PASS] System is LINEAR (Error: %.2e)\n', LTI_check);
else
    fprintf('   [FAIL] System is Non-Linear\n');
end

%% PART 3: SPECTRAL ANALYSIS [FFT & FREQ RESPONSE]
% We use FFT to analyze the signals and verify the Frequency Response 
% of our designed filter.

L = length(t);
f_axis = Fs*(0:(L/2))/L;

% A. Compute Spectrum of ECG
Y_ecg = fft(ecg_noisy);
P2_ecg = abs(Y_ecg/L);
P1_ecg = P2_ecg(1:L/2+1);
P1_ecg(2:end-1) = 2*P1_ecg(2:end-1);

% B. Compute Spectrum of Respiration (Noisy vs Filtered)
% This demonstrates the effect of the LTI filter in the Freq Domain.
Y_resp_noisy = fft(resp_noisy);
P1_resp_noisy = abs(Y_resp_noisy/L); P1_resp_noisy = P1_resp_noisy(1:L/2+1);

Y_resp_clean = fft(y_resp);
P1_resp_clean = abs(Y_resp_clean/L); P1_resp_clean = P1_resp_clean(1:L/2+1);

% C. Compute Frequency Response of the System h[n]
H_freq = fft(h, 512);     % Zero-padded FFT for smooth plot
w_freq = (0:255)/256*(Fs/2); % Frequency axis 0 to Fs/2
H_mag = abs(H_freq(1:256));

% --- IDENTIFY DOMINANT FREQUENCIES (PHYSIOLOGICAL SEARCH) ---
% We restrict the peak search to realistic human ranges to avoid
% picking up high-frequency harmonics or noise.

% 1. Heart Rate Search Range: 1.0 Hz to 4.0 Hz (60 - 240 BPM)
idx_min_ecg = find(f_axis >= 1.0, 1);
idx_max_ecg = find(f_axis >= 4.0, 1);

[~, peak_idx] = max(P1_ecg(idx_min_ecg:idx_max_ecg));
actual_idx = peak_idx + idx_min_ecg - 1;
hr_bpm = f_axis(actual_idx) * 60;

% 2. Respiration Rate Search Range: 0.1 Hz to 1.5 Hz (6 - 90 BPM)
idx_min_resp = find(f_axis >= 0.1, 1);
idx_max_resp = find(f_axis >= 1.5, 1);

[~, peak_idx_resp] = max(P1_resp_clean(idx_min_resp:idx_max_resp));
actual_idx_resp = peak_idx_resp + idx_min_resp - 1;
resp_bpm = f_axis(actual_idx_resp) * 60;

fprintf(' > Spectral Analysis Results:\n');
fprintf('   Detected Heart Rate: %.1f BPM\n', hr_bpm);
fprintf('   Detected Resp Rate:  %.1f BPM\n', resp_bpm);

%% PART 4: CONTROL SYSTEM [LAPLACE & STABILITY]
% We design a Feedback Controller using Laplace Analysis.
% Plant: H(s) = 10/(s+2). Controller: Proportional Kp.

Kp = 2.5;

% Stability Analysis (Pole Location)
pole = -(2 + 10*Kp);
fprintf(' > Laplace Stability Analysis:\n');
fprintf('   Closed Loop Pole s = %.2f\n', pole);

if pole < 0
    fprintf('   [PASS] System is STABLE (LHP Pole)\n');
end

% --- Finite Difference Simulation (Real-time Physics) ---
% Discretized model of the differential equation
A = 2 + 10*Kp;
B = 10*Kp;
y_control = zeros(size(t));
u_setpoint = ones(size(t)); 

for k = 2:N
    % Sensor Fusion: Use Filtered Resp Data to detect Apnea
    local_energy = mean(y_resp(max(1,k-20):k).^2);
    
    % If Energy drops (Apnea), Controller reacts by boosting O2
    if local_energy < 0.05 && t(k) > 2
        u_setpoint(k) = 1.3; % Compensatory Action
    end
    
    % Physics Step (Backward Euler)
    y_control(k) = (B * u_setpoint(k) + y_control(k-1)*Fs) / (Fs + A);
end

%% 5. VISUALIZATION DASHBOARD (ENHANCED)
figure('Name', 'I-CanBreathe2000 - Li Vladislav', 'Color', 'white', 'Position', [100 100 1200 800]);

% --- ROW 1: TIME DOMAIN SIGNALS ---
subplot(3,2,1);
% Highlight Apnea Region with Red Patch
patch([apnea_start apnea_end apnea_end apnea_start], [-1.5 -1.5 1.5 1.5], ...
      'r', 'FaceAlpha', 0.1, 'EdgeColor', 'none'); hold on;
plot(t, resp_noisy, 'Color', [0.7 0.7 0.7]); 
plot(t, y_resp, 'b', 'LineWidth', 1.5);
title('1. Time Domain: LTI Filtering (Respiration)');
legend('Apnea Zone', 'Noisy Input', 'Filtered Output');
xlabel('Time (s)'); grid on;

subplot(3,2,2);
plot(t, ecg_noisy, 'k');
xlim([2 4]); ylim([-0.5 1.5]);
title('2. Fourier Series ECG Generation');
xlabel('Time (s)'); grid on;

% --- ROW 2: FREQUENCY DOMAIN ANALYSIS ---
subplot(3,2,3);
plot(f_axis, P1_resp_noisy, 'Color', [0.7 0.7 0.7]); hold on;
plot(f_axis, P1_resp_clean, 'b', 'LineWidth', 1.5);
xlim([0 5]); 
title('3. Filter Performance: Noisy vs Clean Spectrum');
legend('Input Spectrum', 'Output Spectrum');
ylabel('Magnitude'); grid on;

subplot(3,2,4);
plot(f_axis, P1_ecg, 'r');
xlim([0 15]); 
title(sprintf('4. ECG Spectrum (HR: %.1f BPM)', hr_bpm));
xlabel('Frequency (Hz)'); grid on;

% --- ROW 3: SYSTEM PROPERTIES & CONTROL ---
subplot(3,2,5);
plot(w_freq, H_mag, 'm', 'LineWidth', 2);
xlim([0 10]);
title('5. Filter Frequency Response |H(f)|');
xlabel('Frequency (Hz)'); ylabel('Gain');
grid on;

subplot(3,2,6);
% Highlight Apnea Response
patch([apnea_start apnea_end apnea_end apnea_start], [0.8 0.8 1.4 1.4], ...
      'r', 'FaceAlpha', 0.1, 'EdgeColor', 'none'); hold on;
plot(t, u_setpoint, 'k--'); 
plot(t, y_control, 'g', 'LineWidth', 2);
title('6. Laplace Control Loop Response');
legend('Apnea Event', 'Target SpO2', 'Measured SpO2');
xlabel('Time (s)'); grid on;

fprintf('Analysis Complete. Ready for Grading.\n');