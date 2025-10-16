%% FMCW MIMO Radar with Doppler Beam Sharpening
close all; clear all;

%% Physical Constants
c = physconst('LightSpeed');  % Speed of light (m/s)

%% FMCW Radar Parameters
f0 = 77e9;                      % Starting frequency (77 GHz)
B = 1e9;                        % Bandwidth (1 GHz)
Tc = 100e-6;                    % Chirp duration (100 μs)
fs = 32e6;                      % Sampling rate (32 Ms/s)
T = 100e-6;                     % PRI (Pulse Repetition Interval)
Ld = 256;                       % Total number of chirps in one frame
lambda = c/f0;                  % Wavelength
mu = B/Tc;                      % Frequency modulation rate

%% MIMO Array Configuration (2x4 MIMO)
Mt = 3;                         % Number of transmit antennas
Mr = 4;                         % Number of receive antennas
d = lambda/2;                   % Antenna spacing (half wavelength)
Mvirt = Mt * Mr;                % Total virtual elements (8)

%% Time Parameters
Kd = floor(Tc * fs);            % Number of fast time samples per chirp
t_chirp = (0:Kd-1)/fs;          % Fast time vector
l = 0:(Ld-1);                   % Chirp indices

%% Target Configuration
% Target 1: 50m ahead, 13m to the right
targets(1).x = 50;             
targets(1).y = 13;             
targets(1).rcs = 1;            
targets(1).range = sqrt(targets(1).x^2 + targets(1).y^2);
targets(1).angle = atan2d(targets(1).y, targets(1).x);
targets(1).reflection = exp(-j*4*pi*targets(1).range/lambda);

% Target 2: 50m ahead, 22m to the right  
targets(2).x = 50;             
targets(2).y = -22;             
targets(2).rcs = 1;            
targets(2).range = sqrt(targets(2).x^2 + targets(2).y^2);
targets(2).angle = atan2d(targets(2).y, targets(2).x);
targets(2).reflection = exp(-j*4*pi*targets(2).range/lambda);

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
    radar_x = platform.x ;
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
    
                % f_beat = 2*platform.v0*cos(theta_true)/lambda;   % Hz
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

%% VISUALIZE_SIGNAL_PROCESSING Visualize signal processing results

signal = squeeze(rx_signal(1,1,:));

% Visualize results
figure();
% rx_signal = zeros(signal_Nsamples, Ld, Mvirt);
% dechirped_signal = zeros(signal_Nsamples, Ld, Mvirt);
% Plot received signal example (first virtual channel, first chirp)
plot(t_chirp*1e6, real(signal));
% hold on;
% plot(t_chirp*1e6, real(rx_signal(8,250,:)));
xlabel('Time (\mus)');
ylabel('Amplitude');
title('Received Signal - Real Part (Channel 1, Chirp 1)');
grid on;
xlim([0 30]);

% % FFT of dechirped signal to show beat frequencies
figure();
Y = fft(signal, 2*Kd);  % Zero-pad for better frequency resolution
f_axis = (0:2*Kd-1)*fs/(2*Kd);
Y_mag_dB = 20*log10(abs(Y) + eps);
plot(f_axis/1e6, Y_mag_dB);
xlabel('Frequency (MHz)');
ylabel('Magnitude (dB)');
title('FFT of Dechirped Signal - Beat Frequencies');
grid on;
xlim([0 fs/1e6]);  % Show full frequency range
ylim([max(Y_mag_dB)-60 max(Y_mag_dB)+5]);

%% Range Processing (FFT along fast time)
range_fft = fft(dechirped_signal, 4*Kd, 3);
range_axis = (0:2*Kd-1) * (fs/(2*Kd)) * c / (2*mu);  % Range axis in meters

%% Find target range bins
range_profile = mean(abs(range_fft).^2, [1, 2]);
[~, peak_bins] = sort(range_profile(1:Kd), 'descend');
target_range_bins = peak_bins(1,2);  % Two strongest peaks

% Use the 2 range bins with maximum energy
num_bins = numel(target_range_bins);

% X = zeros(size(range_fft,3));          % accumulate spatial covariance
% for bb = 1:num_bins
%     fprintf('\nTarget Range Bin %d \n', bb);
%     X = squeeze(range_fft(:,:,target_range_bins(bb))) .';   % [virt × chirp]
% end
% figure();
% plot(X);