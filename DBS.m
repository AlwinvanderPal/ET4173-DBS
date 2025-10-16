%% FMCW MIMO Radar with Doppler Beam Sharpening
close all; clear;

%% Physical Constants
c = physconst('LightSpeed');  % Speed of light (m/s)

%% FMCW Radar Parameters
f0 = 77e9;                      % Starting frequency (77 GHz)
B = 1e9;                        % Bandwidth (1 GHz)
Tc = 16e-6;                    % Chirp duration (100 μs)
fs = 32e6;                      % Sampling rate (32 Ms/s)
T = 100e-6;                     % PRI (Pulse Repetition Interval)
Ld = 256;                       % Total number of chirps in one frame
lambda = c/f0;                  % Wavelength
mu = B/Tc;                      % Frequency modulation rate

%% MIMO Array Configuration (2x4 MIMO)
Mt = 2;                         % Number of transmit antennas
Mr = 4;                         % Number of receive antennas
d = lambda/2;                   % Antenna spacing (half wavelength)
Mvirt = Mt * Mr;                % Total virtual elements (8)

%% Time Parameters
Kd = floor(Tc * fs);            % Number of fast time samples per chirp
t_chirp = (0:Kd-1)/fs;          % Fast time vector
l = 0:(Ld-1);                   % Chirp indices

%% Target Configuration
% Target 1: 50m ahead, 13m to the right
targets(1).range = 50;          % Range in meters
targets(1).angle = 10;          % Angle in degrees (positive = right side)
targets(1).rcs = 1;             % Radar cross section
targets(1).x = targets(1).range * cosd(targets(1).angle);  % Forward distance
targets(1).y = targets(1).range * sind(targets(1).angle);  % Cross-range distance
targets(1).reflection = exp(-1j*4*pi*targets(1).range/lambda);

% Target 2: Specify range and angle, calculate x and y
targets(2).range = 55;          % Range in meters  
targets(2).angle = -30;         % Angle in degrees (negative = left side)
targets(2).rcs = 1;             % Radar cross section
targets(2).x = targets(2).range * cosd(targets(2).angle);  % Forward distance
targets(2).y = targets(2).range * sind(targets(2).angle);  % Cross-range distance
targets(2).reflection = exp(-1j*4*pi*targets(2).range/lambda);

% targets(3).range = 52;          % Range in meters  
% targets(3).angle = -5;         % Angle in degrees (negative = left side)
% targets(3).rcs = 1;             % Radar cross section
% targets(3).x = targets(3).range * cosd(targets(3).angle);  % Forward distance
% targets(3).y = targets(3).range * sind(targets(3).angle);  % Cross-range distance
% 
% targets(4).range = 52;          % Range in meters  
% targets(4).angle = 10;         % Angle in degrees (negative = left side)
% targets(4).rcs = 1;             % Radar cross section
% targets(4).x = targets(4).range * cosd(targets(4).angle);  % Forward distance
% targets(4).y = targets(4).range * sind(targets(4).angle);  % Cross-range distance

%% Platform Movement
platform.v0 = 10;               % Forward velocity (m/s)
platform.x = 0;                % Cross-forward velocity (m/s)
platform.y = 0;                % Y-direction for side-looking radar

%% Create Antenna Positions
% Transmit antenna positions
tx_pos = zeros(3, Mt);
for i = 1:Mt
    tx_pos(2, i) = (i-1) * d * Mr;  % y-axis positions
end

% Receive antenna positions  
rx_pos = zeros(3, Mr);
for i = 1:Mr
    rx_pos(2, i) = (i-1) * d;       % y-axis positions
end

% Virtual Array Configuration
virt_pos = zeros(2, Mvirt);
idx = 1;
for tx_idx = 1:Mt
    for rx_idx = 1:Mr
        % Virtual element position (y-coordinate for cross-range)
        virt_pos(2, idx) = (tx_idx-1)*Mr*d + (rx_idx-1)*d;
        idx = idx + 1;
    end
end

%% Generate FMCW Signal
s0 = exp(1j*2*pi*(f0*t_chirp + 0.5*mu*t_chirp.^2));

%% PROCESS_MIMO_SIGNALS Process MIMO signal transmission, reception, and dechirping

% Initialize transmitted signal matrix
% Rows: fast time samples, Columns: chirp number
s_tx = zeros(Kd, Ld);

% Initialize received signal storage
% For MIMO: each Tx-Rx pair creates a virtual channel
% Dimensions: [virtual_channels, slow_time, fast_time]
rx_signal = zeros(Mvirt, Ld, Kd);
dechirped_signal = zeros(Mvirt, Ld, Kd);

fprintf('Processing MIMO signals...\n');
for chirp_idx = 1:Ld
    if mod(chirp_idx, 50) == 0
        fprintf('Processing chirp %d/%d\n', chirp_idx, Ld);
    end

    % Current slow time
    t_current = (chirp_idx - 1) * T;
    
    % Update radar position due to movement
    radar_x = platform.x;
    radar_y = platform.y+ platform.v0 * t_current;  % No lateral movement
    
    % Process each virtual antenna
    virt_idx = 1;
    for tx_idx = 1:Mt  % Transmit antenna index
        for rx_idx = 1:Mr  % Receive antenna index
            rx_channel = zeros(Kd, 1);
            
            % Current Tx and Rx positions (accounting for radar movement)
            tx_x = radar_x + tx_pos(1, tx_idx);
            tx_y = radar_y + tx_pos(2, tx_idx);
            rx_x = radar_x + rx_pos(1, rx_idx);
            rx_y = radar_y + rx_pos(2, rx_idx);
    
            virt_x = radar_x + virt_pos(1, virt_idx);
            virt_y = radar_y + virt_pos(2, virt_idx);

            % Process each target
            for target_idx = 1:length(targets)
                target = targets(target_idx);
    
                R_tx = sqrt((target.x - tx_x)^2 + (target.y - tx_y)^2);
                R_rx = sqrt((target.x - rx_x)^2 + (target.y - rx_y)^2);
                
                R_total = R_tx + R_rx;  % Total path length
                Do = R_total/2;

                % Do = sqrt((target.x - virt_x)^2 + (target.y - (virt_y + virt_idx*d))^2);

                % DOA phase for virtual array element
                theta_true = atan2(target.y - radar_y, target.x - radar_x);
                phi_spatial = 2*pi*virt_pos(2, virt_idx)*sin(theta_true)/lambda;
                vr = platform.v0*cos(theta_true);
    
                f_do = 2*vr*f0/c;
                % Generate received signal with correct beat frequency
                for k = 1:Kd
                    t_sample = t_chirp(k);
                    gamma_o = R_total*(t_sample + chirp_idx*T)/c;
                    % FMCW beat signal from paper 1
                    beat_signal = target.rcs * exp(1j*phi_spatial) * ...
                                  exp(-1j*2*pi*f_do*T*chirp_idx) * ...
                                  exp(-1j*2*pi*mu*Do/c*k/fs);
                    % % FMCW beat signal from paper 2 (not working)
                    % dechirped = target.rcs * exp(1j*phi_spatial) * ...
                    %               exp(-1j*2*pi*(f_do*chirp_idx*T+mu*gamma_o*k)) * ...
                    %               exp(-1j*2*pi*mu*2*vr/c*T*chirp_idx*k);
                    rx_channel(k) = rx_channel(k) + beat_signal;
                end
            end
            
            % Add noise
            noise_power = 1e-6;
            rx_channel = rx_channel + sqrt(noise_power/2)*(randn(Kd,1) + 1j*randn(Kd,1));
    
            % Store received signal
            rx_signal(virt_idx, chirp_idx, :) = rx_channel;
            
            % Dechirping (for FMCW, this is already the beat signal)
            dechirped_signal(virt_idx, chirp_idx, :) = rx_channel;
            
            virt_idx = virt_idx + 1;
        end
    end
end
plot(real(rx_channel(1:Kd)));   

%% Range Processing (FFT along fast time)
range_fft = fft(dechirped_signal, 4*Kd, 3);
range_axis = (0:2*Kd-1) * (fs/(2*Kd)) * c / (2*mu);  % Range axis in meters

%% Find target range bins
range_profile = mean(abs(range_fft).^2, [1, 2]);
[~, peak_bins] = sort(range_profile(1:Kd), 'descend');
target_range_bins = peak_bins(1,2);  % Two strongest peaks

fprintf('\nRange Analysis:\n');
for i = 1:length(target_range_bins)
    bin = target_range_bins(i);
    estimated_range = range_axis(bin);
    fprintf('Peak %d at bin %d: Range = %.2f m\n', i, bin, estimated_range);
end

%% DOA Processing
theta_search = -60:0.5:60;
num_angles = length(theta_search);

% Use the 2 range bins with maximum energy
num_bins = numel(target_range_bins);

R_XX = zeros(size(range_fft,1));          % accumulate spatial covariance
for bb = 1:num_bins
    fprintf('\nTarget Range Bin %d \n', bb);
    X = squeeze(range_fft(:,:,target_range_bins(bb))) .';   % [virt × chirp]
    R_XX = R_XX + X' * X / Ld;    % spatial covariance for this bin
end
R_XX = R_XX/num_bins;         % average over the selected bins

%% MIMO Array DOA Estimation
P_DBF = zeros(1, num_angles);
% X_mimo = mean(DAM, 2);  % Average over chirps for MIMO processing

for idx = 1:num_angles
    theta = theta_search(idx) * pi/180;
    
    % Spatial steering vector for MIMO array (Equation 11)
    a_theta = exp(-1j*2*pi*d*sin(theta)/lambda * (0:Mvirt-1).');

    % Beamformer output
    P_DBF(idx) = (a_theta' * R_XX * a_theta) / (a_theta' * a_theta);
end
P_DBF_dB = 10*log10(P_DBF / max(P_DBF));

%% Doppler Beam Sharpening (DBS)
P_DBS = zeros(1, num_angles);

R_XH_XH = zeros(size(range_fft,2));          % accumulate spatial covariance
for bb = 1:num_bins
    fprintf('\nTarget Range Bin %d \n', bb);
    X = squeeze(range_fft(:,:,target_range_bins(bb)) .');   % [virt × chirp]
    R_XH_XH = R_XH_XH + X * X' / Mvirt;    % spatial covariance for this bin
end
R_XH_XH = R_XH_XH/num_bins;         % average over the selected bins

for idx = 1:num_angles
    theta = theta_search(idx) * pi/180;
    
    % Doppler steering vector (Equation 14)
    % For forward-looking radar: cos(theta) term for Doppler
    a_doppler = exp(-1j*2*pi*2*platform.v0*T*cos(theta)/lambda * (0:Ld-1).');

    % DBS power calculation (Equation 15)
    P_DBS(idx) = real(a_doppler' * R_XH_XH * a_doppler) / (a_doppler' * a_doppler);
end
P_DBS_dB = 10*log10(P_DBS / max(P_DBS));

%% Combined MIMO + DBS Processing
P_combined = (P_DBF .* P_DBS)/2;
P_combined_normalized = P_combined / max(P_combined);
P_combined_dB = 10*log10(P_combined_normalized + eps);

%% Visualization
figure();
subplot(1,2,1);
plot(theta_search, P_DBF_dB, 'b-', 'LineWidth', 2, 'DisplayName', 'MIMO DBF');
hold on;
plot(theta_search, P_DBS_dB, 'r-', 'LineWidth', 2, 'DisplayName', 'DBS');
% plot(theta_search, P_combined_dB, 'g-', 'LineWidth', 2, 'DisplayName', 'DBF + DBS');

% Mark true target angles
for i = 1:length(targets)
    if i == 1
        % xline(targets(i).angle, 'g--', 'LineWidth', 1.5, 'DisplayName', 'Ground truth');
        plot([targets(i).angle targets(i).angle],[-50 0], '--', 'DisplayName','Ground truth', 'LineWidth',1.5, 'Color',[0 0 0]);
    else 
        % xline(targets(i).angle, 'g--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot([targets(i).angle targets(i).angle],[-50 0], '--', 'HandleVisibility', 'off', 'LineWidth',1.5, 'Color',[0 0 0]);
    end 
end

xlabel('Angle (degrees)');
ylabel('Normalized Power (dB)');
title('DOA Estimation: MIMO vs DBS');
grid on;
xlim([-50 50]);
ylim([-40 5]);
legend('show');


subplot(1,2,2);
plot(theta_search, P_DBF_dB, 'b-', 'LineWidth', 2, 'DisplayName', 'MIMO DBF');
hold on;
plot(theta_search, P_DBS_dB, 'r-', 'LineWidth', 2, 'DisplayName', 'DBS');
plot(theta_search, P_combined_dB, 'g-', 'LineWidth', 2, 'DisplayName', 'DBF * DBS');

% Mark true target angles
for i = 1:length(targets)
    if i == 1
        % xline(targets(i).angle, 'g--', 'LineWidth', 1.5, 'DisplayName', 'Ground truth');
        plot([targets(i).angle targets(i).angle],[-50 0], '--', 'DisplayName','Ground truth', 'LineWidth',1.5, 'Color',[0 0 0]);
    else 
        % xline(targets(i).angle, 'g--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot([targets(i).angle targets(i).angle],[-50 0], '--', 'HandleVisibility', 'off', 'LineWidth',1.5, 'Color',[0 0 0]);
    end 
end

xlabel('Angle (degrees)');
ylabel('Normalized Power (dB)');
title('DOA Estimation: MIMO vs DBS');
grid on;
xlim([-50 50]);
ylim([-40 5]);
legend('show');

%% Results Summary
fprintf('\n=== RESULTS SUMMARY ===\n');
fprintf('Target Configuration:\n');
for i = 1:length(targets)
    fprintf('Target %d: Position(%.1f,%.1f)m, Range=%.2fm, Angle=%.1f°\n', ...
        i, targets(i).x, targets(i).y, targets(i).range, targets(i).angle);
end

% Find peaks in DOA estimates
[~, mimo_peaks] = findpeaks(real(P_DBF_dB), 'MinPeakHeight', -10);
[~, dbs_peaks] = findpeaks(real(P_DBS_dB), 'MinPeakHeight', -10);

fprintf('\nDOA Estimation Results:\n');
fprintf('MIMO peaks at: ');
if ~isempty(mimo_peaks)
    for i = 1:length(mimo_peaks)
        fprintf('%.1f° ', theta_search(mimo_peaks(i)));
    end
else
    fprintf('No peaks detected');
end
fprintf('\n');

fprintf('DBS peaks at: ');
if ~isempty(dbs_peaks)
    for i = 1:length(dbs_peaks)
        fprintf('%.1f° ', theta_search(dbs_peaks(i)));
    end
else
    fprintf('No peaks detected');
end
fprintf('\n');


