%% FMCW MIMO Radar with Doppler Beam Sharpening - Velocity Impact Analysis
close all; clear all;

%% Physical Constants
c = physconst('LightSpeed');  % Speed of light (m/s)

%% FMCW Radar Parameters
f0 = 77e9;                      % Starting frequency (77 GHz)
B = 1e9;                        % Bandwidth (1 GHz)
Tc = 16e-6;                     % Chirp duration (16 μs)
fs = 32e6;                      % Sampling rate (32 Ms/s)
T = 100e-6;                     % PRI (Pulse Repetition Interval)
Ld = 256;                       % Total number of chirps in one frame
lambda = c/f0;                  % Wavelength
mu = B/Tc;                      % Frequency modulation rate

%% MIMO Array Configuration (3x4 MIMO)
Mt = 3;                         % Number of transmit antennas
Mr = 4;                         % Number of receive antennas
d = lambda/2;                   % Antenna spacing (half wavelength)
Mvirt = Mt * Mr;                % Total virtual elements (12)

%% Time Parameters
Kd = floor(Tc * fs);            % Number of fast time samples per chirp
t_chirp = (0:Kd-1)/fs;          % Fast time vector
l = 0:(Ld-1);                   % Chirp indices

%% Target Configuration
% Target 1: 50m ahead, 13m to the right
targets(1).range = 52;          % Range in meters
targets(1).angle = 15;          % Angle in degrees (positive = right side)
targets(1).rcs = 1;             % Radar cross section
targets(1).x = targets(1).range * cosd(targets(1).angle);  % Forward distance
targets(1).y = targets(1).range * sind(targets(1).angle);  % Cross-range distance
targets(1).reflection = exp(-1j*4*pi*targets(1).range/lambda);

% Target 2: Specify range and angle, calculate x and y
targets(2).range = 52;          % Range in meters  
targets(2).angle = 20;         % Angle in degrees (negative = left side)
targets(2).rcs = 1;             % Radar cross section
targets(2).x = targets(2).range * cosd(targets(2).angle);  % Forward distance
targets(2).y = targets(2).range * sind(targets(2).angle);  % Cross-range distance
targets(2).reflection = exp(-1j*4*pi*targets(2).range/lambda);

%% Velocity Analysis Setup
v0_values = [0.5, 5, 10, 20];  % Different forward velocities (m/s)
num_velocities = length(v0_values);

% Storage for results
P_DBF_all = zeros(num_velocities, 241);  % 241 = length of theta_search
P_DBS_all = zeros(num_velocities, 241);
P_combined_all = zeros(num_velocities, 241);
beamwidth_mimo_all = zeros(num_velocities, 1);
beamwidth_dbs_all = zeros(num_velocities, 1);

%% DOA Processing Setup
theta_search = -60:0.5:60;
num_angles = length(theta_search);

%% Create Antenna Positions (done once)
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
        virt_pos(2, idx) = (tx_idx-1)*Mr*d + (rx_idx-1)*d;
        idx = idx + 1;
    end
end

%% Generate FMCW Signal (done once)
s0 = exp(1j*2*pi*(f0*t_chirp + 0.5*mu*t_chirp.^2));

%% Main Processing Loop for Different Velocities
for v_idx = 1:num_velocities
    platform.v0 = v0_values(v_idx);
    platform.x = 0;
    platform.y = 0;
    
    fprintf('\n=== Processing Velocity %.1f m/s (%d/%d) ===\n', platform.v0, v_idx, num_velocities);
    
    %% Signal Processing
    rx_signal = zeros(Mvirt, Ld, Kd);
    dechirped_signal = zeros(Mvirt, Ld, Kd);
    
    fprintf('Processing MIMO signals...\n');
    for chirp_idx = 1:Ld
        if mod(chirp_idx, 64) == 0
            fprintf('  Chirp %d/%d\n', chirp_idx, Ld);
        end

        % Current slow time
        t_current = (chirp_idx - 1) * T;
        
        % Update radar position due to movement
        radar_x = platform.x;
        radar_y = platform.y + platform.v0 * t_current;
        
        % Process each virtual antenna
        virt_idx = 1;
        for tx_idx = 1:Mt
            for rx_idx = 1:Mr
                rx_channel = zeros(Kd, 1);
                
                % Current Tx and Rx positions
                tx_x = radar_x + tx_pos(1, tx_idx);
                tx_y = radar_y + tx_pos(2, tx_idx);
                rx_x = radar_x + rx_pos(1, rx_idx);
                rx_y = radar_y + rx_pos(2, rx_idx);

                % Process each target
                for target_idx = 1:length(targets)
                    target = targets(target_idx);

                    R_tx = sqrt((target.x - tx_x)^2 + (target.y - tx_y)^2);
                    R_rx = sqrt((target.x - rx_x)^2 + (target.y - rx_y)^2);
                    
                    R_total = R_tx + R_rx;
                    Do = R_total/2;

                    % DOA phase for virtual array element
                    theta_true = atan2(target.y - radar_y, target.x - radar_x);
                    phi_spatial = 2*pi*virt_pos(2, virt_idx)*sin(theta_true)/lambda;
                    vr = platform.v0*cos(theta_true);

                    f_do = 2*vr*f0/c;
                    
                    % Generate received signal
                    for k = 1:Kd
                        beat_signal = target.rcs * exp(1j*phi_spatial) * ...
                                      exp(-1j*2*pi*f_do*T*chirp_idx) * ...
                                      exp(-1j*2*pi*mu*Do/c*k/fs);
                        rx_channel(k) = rx_channel(k) + beat_signal;
                    end
                end
                
                % Add noise
                noise_power = 1e-6;
                rx_channel = rx_channel + sqrt(noise_power/2)*(randn(Kd,1) + 1j*randn(Kd,1));

                % Store signals
                rx_signal(virt_idx, chirp_idx, :) = rx_channel;
                dechirped_signal(virt_idx, chirp_idx, :) = rx_channel;
                
                virt_idx = virt_idx + 1;
            end
        end
    end

    %% Range Processing
    range_fft = fft(dechirped_signal, 4*Kd, 3);
    range_axis = (0:2*Kd-1) * (fs/(2*Kd)) * c / (2*mu);

    % Find target range bins
    range_profile = mean(abs(range_fft).^2, [1, 2]);
    [~, peak_bins] = sort(range_profile(1:Kd), 'descend');
    target_range_bins = peak_bins(1,2);

    %% MIMO Array DOA Estimation
    num_bins = numel(target_range_bins);
    R_XX = zeros(size(range_fft,1));
    for bb = 1:num_bins
        X = squeeze(range_fft(:,:,target_range_bins(bb))) .';
        R_XX = R_XX + X' * X / Ld;
    end
    R_XX = R_XX/num_bins;

    P_DBF = zeros(1, num_angles);
    for idx = 1:num_angles
        theta = theta_search(idx) * pi/180;
        a_theta = exp(-1j*2*pi*d*sin(theta)/lambda * (0:Mvirt-1).');
        P_DBF(idx) = (a_theta' * R_XX * a_theta) / (a_theta' * a_theta);
    end
    P_DBF_dB = 10*log10(P_DBF / max(P_DBF));
    P_DBF_all(v_idx, :) = P_DBF_dB;

    %% Doppler Beam Sharpening (DBS)
    R_XH_XH = zeros(size(range_fft,2));
    for bb = 1:num_bins
        X = squeeze(range_fft(:,:,target_range_bins(bb)) .');
        R_XH_XH = R_XH_XH + X * X' / Mvirt;
    end
    R_XH_XH = R_XH_XH/num_bins;

    P_DBS = zeros(1, num_angles);
    for idx = 1:num_angles
        theta = theta_search(idx) * pi/180;
        a_doppler = exp(-1j*2*pi*2*platform.v0*T*cos(theta)/lambda * (0:Ld-1).');
        P_DBS(idx) = real(a_doppler' * R_XH_XH * a_doppler) / (a_doppler' * a_doppler);
    end
    P_DBS_dB = 10*log10(P_DBS / max(P_DBS));
    P_DBS_all(v_idx, :) = P_DBS_dB;

    %% Combined Processing
    P_combined = (P_DBF .* P_DBS)/2;
    P_combined_normalized = P_combined / max(P_combined);
    P_combined_dB = 10*log10(P_combined_normalized + eps);
    P_combined_all(v_idx, :) = P_combined_dB;

    %% Calculate Beamwidths
    half_power_mimo = find(P_DBF_dB >= -3);
    half_power_dbs = find(P_DBS_dB >= -3);

    if ~isempty(half_power_mimo)
        beamwidth_mimo_all(v_idx) = max(theta_search(half_power_mimo)) - min(theta_search(half_power_mimo));
    else
        beamwidth_mimo_all(v_idx) = NaN;
    end

    if ~isempty(half_power_dbs)
        beamwidth_dbs_all(v_idx) = max(theta_search(half_power_dbs)) - min(theta_search(half_power_dbs));
    else
        beamwidth_dbs_all(v_idx) = NaN;
    end

    fprintf('  MIMO 3dB beamwidth: %.2f°\n', beamwidth_mimo_all(v_idx));
    fprintf('  DBS 3dB beamwidth: %.2f°\n', beamwidth_dbs_all(v_idx));
end

%% Visualization
colors = ['b', 'r', 'g', 'm'];
line_styles = {'-', '--', '-.', ':'};

% Individual plots for each velocity
figure('Position', [100, 100, 1400, 1000]);
% Adjust subplot spacing
% subplot_tight = @(m,n,p,margins) subplot('Position', [(margins(1)+(p-1-(p-1>=n)*n)*((1-margins(1)-margins(3))/n)), (margins(2)+(floor((p-1)/n))*((1-margins(2)-margins(4))/m)), ((1-margins(1)-margins(3))/n), ((1-margins(2)-margins(4))/m)]);
% margins = [0.9, 0.9, 0.9, 0.9]; % [left, bottom, right, top]

for v_idx = 1:num_velocities
    subplot(2, 2, v_idx);
    
    plot(theta_search, P_DBF_all(v_idx, :), 'b-', 'LineWidth', 2, 'DisplayName', 'MIMO DBF');
    hold on;
    plot(theta_search, P_DBS_all(v_idx, :), 'r-', 'LineWidth', 2, 'DisplayName', 'DBS');
    plot(theta_search, P_combined_all(v_idx, :), 'g-', 'LineWidth', 2, 'DisplayName', 'DBF + DBS');

    % Mark true target angles
    for i = 1:length(targets)
        plot([targets(i).angle targets(i).angle], [-50 0], 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end

    xlabel('Angle (degrees)');
    ylabel('Normalized Power (dB)');
    title(sprintf('v_0 = %.1f m/s', ...
                  v0_values(v_idx)));
    grid on;
    xlim([-50 50]);
    ylim([-40 5]);
    if v_idx == 1
        legend('MIMO DBF', 'DBS', 'DBF + DBS', 'Ground Truth', 'Location', 'southwest');
    end
end

% Combined comparison plot - MIMO
figure('Position', [200, 200, 1200, 400]);
subplot(1, 3, 1);
for v_idx = 1:num_velocities
    plot(theta_search, P_DBF_all(v_idx, :), colors(v_idx), 'LineStyle', line_styles{v_idx}, ...
         'LineWidth', 2, 'DisplayName', sprintf('v_0 = %.1f m/s', v0_values(v_idx)));
    hold on;
end
% Mark true target angles
for i = 1:length(targets)
    plot([targets(i).angle targets(i).angle], [-50 0], 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Angle (degrees)');
ylabel('Normalized Power (dB)');
title('MIMO DBF - Velocity Comparison');
grid on;
xlim([-50 50]);
ylim([-40 5]);
legend('show', 'Location', 'southwest');

% Combined comparison plot - DBS
subplot(1, 3, 2);
for v_idx = 1:num_velocities
    plot(theta_search, P_DBS_all(v_idx, :), colors(v_idx), 'LineStyle', line_styles{v_idx}, ...
         'LineWidth', 2, 'DisplayName', sprintf('v_0 = %.1f m/s', v0_values(v_idx)));
    hold on;
end
% Mark true target angles
for i = 1:length(targets)
    plot([targets(i).angle targets(i).angle], [-50 0], 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Angle (degrees)');
ylabel('Normalized Power (dB)');
title('DBS - Velocity Comparison');
grid on;
xlim([-50 50]);
ylim([-40 5]);
legend('show', 'Location', 'southwest');

% Combined comparison plot - Combined
subplot(1, 3, 3);
for v_idx = 1:num_velocities
    plot(theta_search, P_combined_all(v_idx, :), colors(v_idx), 'LineStyle', line_styles{v_idx}, ...
         'LineWidth', 2, 'DisplayName', sprintf('v_0 = %.1f m/s', v0_values(v_idx)));
    hold on;
end
% Mark true target angles
for i = 1:length(targets)
    plot([targets(i).angle targets(i).angle], [-50 0], 'k--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
end
xlabel('Angle (degrees)');
ylabel('Normalized Power (dB)');
title('DBF + DBS - Velocity Comparison');
grid on;
xlim([-50 50]);
ylim([-40 5]);
legend('show', 'Location', 'southwest');
