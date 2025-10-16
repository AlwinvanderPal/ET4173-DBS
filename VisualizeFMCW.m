clear; close all;
%% VISUALIZE_FMCW_SIGNAL Visualize the generated FMCW signal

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
%% Time Parameters
Kd = floor(Tc * fs);            % Number of fast time samples per chirp
t_chirp = (0:Kd-1)/fs;          % Fast time vector

% Generate FMCW Chirp Signal
% Single chirp signal s0(t) from equation (1)
s0 = exp(1j*2*pi*(f0*t_chirp + 0.5*mu*t_chirp.^2));

% Generate periodic transmitted signal for all chirps
% From equation (2): s(t) = s(t' + lT)
% where t' is fast time and l is chirp index

% Initialize transmitted signal matrix
% Rows: fast time samples, Columns: chirp number
s_tx = zeros(Kd, Ld);

for chirp_idx = 1:Ld
    s_tx(:, chirp_idx) = s0;
end

figure();

% Number of chirps to display
num_chirps_display = 10;

% Create time vector for multiple chirps
t_multi = [];
f_inst_multi = [];
s_multi = [];

for chirp_idx = 0:num_chirps_display
    t_offset = chirp_idx * T;
    t_current = t_chirp + t_offset;
    t_multi = [t_multi, t_current];
    
    % Instantaneous frequency for this chirp
    f_inst_current = f0 + mu*t_chirp;
    f_inst_multi = [f_inst_multi, f_inst_current];
    
    % Signal for this chirp
    s_multi = [s_multi, s0];
end

subplot(3,1,1);
plot(t_multi*1e6, real(s_multi));
xlabel('Time (\mus)');
ylabel('Amplitude');
title(sprintf('FMCW Signal - Real Part (%d Chirps)', num_chirps_display));
grid on;
xlim([0 num_chirps_display*T*1e6]);

subplot(3,1,2);
% Plot instantaneous frequency showing sawtooth pattern
plot(t_multi*1e6, f_inst_multi/1e9, 'b', 'LineWidth', 1.5);
hold on;
% Add vertical lines to show chirp boundaries
for k = 1:num_chirps_display-1
    xline(k*T*1e6, '--r', 'Alpha', 0.5);
end
hold off;
xlabel('Time (\mus)');
ylabel('Frequency (GHz)');
title('Instantaneous Frequency - Multiple Chirps (Sawtooth Pattern)');
grid on;
xlim([0 num_chirps_display*T*1e6]);
ylim([f0/1e9-0.5, (f0+B)/1e9+0.5]);

subplot(3,1,3);
% Zoom in on first 3 chirps
num_chirps_zoom = 3;
t_zoom = t_multi(1:num_chirps_zoom*Kd);
f_inst_zoom = f_inst_multi(1:num_chirps_zoom*Kd);

plot(t_zoom*1e6, f_inst_zoom/1e9, 'b', 'LineWidth', 2);
hold on;
% Add chirp boundaries
for k = 1:num_chirps_zoom-1
    xline(k*T*1e6, '--r', 'Alpha', 0.5);
end
% Add frequency limits
yline(f0/1e9, ':k', 'f_0', 'LineWidth', 1.5);
yline((f0+B)/1e9, ':k', 'f_0+B', 'LineWidth', 1.5);
hold off;
xlabel('Time (\mus)');
ylabel('Frequency (GHz)');
title('Instantaneous Frequency - Zoomed View (3 Chirps)');
grid on;
xlim([0 num_chirps_zoom*T*1e6]);
ylim([f0/1e9-0.5, (f0+B)/1e9+0.5]);

