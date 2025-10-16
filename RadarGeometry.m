clear; close all;

% %% Target Configuration
% % Target 1: 50m ahead, 13m to the right
% targets(1).x = 50;
% targets(1).y = 13;
% targets(1).rcs = 1;
% targets(1).range = sqrt(targets(1).x^2 + targets(1).y^2);
% targets(1).angle = atan2d(targets(1).y, targets(1).x);
% targets(1).reflection = exp(-1j*4*pi*targets(1).range/lambda);
% 
% % Target 2: 50m ahead, 22m to the left
% targets(2).x = 50;
% targets(2).y = 22;
% targets(2).rcs = 1;
% targets(2).range = sqrt(targets(2).x^2 + targets(2).y^2);
% targets(2).angle = atan2d(targets(2).y, targets(2).x);
% targets(2).reflection = exp(-1j*4*pi*targets(2).range/lambda);

%% Target Configuration
% Target 1: 50m ahead, 13m to the right
targets(1).range = 52;          % Range in meters
targets(1).angle = 15;          % Angle in degrees (positive = right side)
targets(1).rcs = 1;             % Radar cross section
targets(1).x = targets(1).range * cosd(targets(1).angle);  % Forward distance
targets(1).y = targets(1).range * sind(targets(1).angle);  % Cross-range distance
% targets(1).reflection = exp(-1j*4*pi*targets(1).range/lambda);

% Target 2: Specify range and angle, calculate x and y
targets(2).range = 52;          % Range in meters  
targets(2).angle = 20;         % Angle in degrees (negative = left side)
targets(2).rcs = 1;             % Radar cross section
targets(2).x = targets(2).range * cosd(targets(2).angle);  % Forward distance
targets(2).y = targets(2).range * sind(targets(2).angle);  % Cross-range distance
% targets(2).reflection = exp(-1j*4*pi*targets(2).range/lambda);

%% Platform Movement
platform.v0 = 10; % Forward velocity (m/s)
platform.x = 0;   % Initial X position
platform.y = 0;   % Initial Y position

%% DISPLAY_CONFIGURATION Display system configuration parameters
% Visualization
figure('Position',[0, 0, 600, 300]);

% Plot targets
colors = {'ro', 'bo', 'go', 'mo'}; % Different colors for multiple targets
for i = 1:length(targets)
    color_idx = mod(i-1, length(colors)) + 1;
    plot(targets(i).x, targets(i).y, colors{color_idx}, 'MarkerSize', 10, 'MarkerFaceColor', colors{color_idx}(1));
    hold on;
    
    % Add angle annotations
    text(targets(i).x+2, targets(i).y, sprintf('T%d: \\theta=%.1f°', i, targets(i).angle), 'FontSize', 10);
    
    % Add dotted lines from radar to targets showing initial range
    plot([platform.x, targets(i).x], [platform.y, targets(i).y], ':', ...
         'Color', colors{color_idx}(1), 'LineWidth', 2);
    
    % Add range annotations at midpoint of the line
    mid_x = (platform.x + targets(i).x) / 2;
    mid_y = (platform.y + targets(i).y) / 2;
    
    % Offset the text slightly to avoid overlap with the line
    offset_x = -3;
    offset_y = 2;
    if targets(i).y < 0  % For targets below x-axis
        offset_y = -4;
    end
    
    if i == 1
        text(mid_x - offset_x, mid_y - offset_y, sprintf('R=%.1fm', targets(i).range), ...
             'FontSize', 9, 'Color', colors{color_idx}(1), 'FontWeight', 'bold', ...
             'BackgroundColor', 'white', 'EdgeColor', colors{color_idx}(1));
    else 
         text(mid_x + offset_x, mid_y + offset_y, sprintf('R=%.1fm', targets(i).range), ...
                 'FontSize', 9, 'Color', colors{color_idx}(1), 'FontWeight', 'bold', ...
                 'BackgroundColor', 'white', 'EdgeColor', colors{color_idx}(1));
    end
end

% Plot initial radar position
plot(platform.x, platform.y, 'ks', 'MarkerSize', 12, 'MarkerFaceColor', 'k');

% Add arrows to show movement direction
quiver(platform.x, platform.y, 5, 0, 'k', 'LineWidth', 3, 'MaxHeadSize', 0.5);

% Add radar label
text(platform.x-8, platform.y+3, 'Radar', 'FontSize', 10, 'FontWeight', 'bold');

% Format plot
grid on;
axis equal;
xlabel('X - Forward Direction (m)');
ylabel('Y - Cross-range Direction (m)');
title('Forward-Looking Radar Geometry with Initial Range Lines');
xlim([-10 70]);
ylim([-30 30]);

% Create legend with proper handles
h_targets = [];
for i = 1:length(targets)
    color_idx = mod(i-1, length(colors)) + 1;
    h_targets(end+1) = plot(NaN, NaN, colors{color_idx}, 'MarkerSize', 10, 'MarkerFaceColor', colors{color_idx}(1));
end
h_radar = plot(NaN, NaN, 'ks', 'MarkerSize', 12, 'MarkerFaceColor', 'k');
h_range = plot(NaN, NaN, ':', 'Color', 'k', 'LineWidth', 2);

legend_entries = {};
for i = 1:length(targets)
    legend_entries{end+1} = sprintf('Target %d', i);
end
legend_entries{end+1} = 'Radar Position';
legend_entries{end+1} = 'Range Lines';

legend([h_targets, h_radar, h_range], legend_entries, 'Location', 'northwest');

legend([h_targets, h_radar, h_arrow, h_range], legend_entries, 'Location', 'northwest');

% Display target information in command window
fprintf('Target Configuration:\n');
fprintf('=====================\n');
for i = 1:length(targets)
    fprintf('Target %d:\n', i);
    fprintf('  Position: (%.1f, %.1f) m\n', targets(i).x, targets(i).y);
    fprintf('  Range: %.2f m\n', targets(i).range);
    fprintf('  Angle: %.1f°\n', targets(i).angle);
    fprintf('\n');
end

% Calculate and display angular separation
if length(targets) >= 2
    angle_separation = abs(targets(2).angle - targets(1).angle);
    fprintf('Angular separation between targets: %.1f°\n', angle_separation);
end