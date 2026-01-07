clc;
clear all;
close all;

scaling_factor = 1/800*2*pi*4.62*4.62/4; % stroke to mm^3
pastelColor = [0.6, 0.6, 1];  % Light blue
load("myColorMatrix.mat", "myColorMatrix");
myColorMatrix([2,4,6,8,10], :) = 0.5*myColorMatrix([2,4,6,8,10], :) + 0.5*[1, 1, 1];
for i=1:10
    myColorMatrix(i+10, :) = flip(myColorMatrix(i, :));
end

f = figure;
% f.Position = [100 100 600 450];
f.Position = [100 100 600 300];
grid on;
hold on; box on;
% plot([0,0], [-20, 80], '-', 'Color', [0.2, 0.2, 0.2 0.5], 'LineWidth', 0.05);
% plot([-100, 600], [0, 0], '-', 'Color', [0.2, 0.2, 0.2, 0.5], 'LineWidth', 0.05);

V = [];
Vdot = [];
P = [];
% range = 1;
range = [1,2,3,4,5];
% range = [6,7,8,9, 10];
for trial = range
    temp1 = dir(append("set", num2str(trial), "_*"));
    temp2 = dir(append(temp1(1).name, "\", "COM3*.txt"));
    fileID2 = fopen(append(temp1(1).name, "\", temp2(1).name), "r"); append(temp1(1).name, "\", temp2(1).name)
    data = fscanf(fileID2, "%d:%d:%d:%d -> F: %d P: %f, %f, %f d: %d, %d, %d cycle: %d\n", [12, Inf])';

    [N, ~] = size(data);
    t = 60*60*data(:, 1) + 60*data(:, 2) + data(:, 3) + 0.001*data(:, 4);
    p = data(:, 6:8);
    s = data(:, 9:11) * scaling_factor;    
    temp = trial - 5;
    % if temp == 1gggggggggggggggggggggggggggggggggggggggggggggggggggggggh
    %     trial = 1;
    % elseif temp == 6
    %     trial = 2;
    % else
    %     trial = 3;
    % end
    % s(:, 1) = s(:, 3);
    % p(:, 1) = p(:, 3);
    if trial == 10
        p10 = load('5_for_10_p.mat');
        s10 = load('5_for_10.mat', 'V');
        len10 = length(p10.b);
        if N > len10
            p(len10+1:end, :) = [];
            s(len10+1:end, :) = [];
        end
        p(:, 1) = p10.b;
        s(:, 1) = s10.V;
    end

    vol = s(:, 1);
    press =  smooth(p(:, 1));
    plot(s(:, 1), smooth(p(:, 1)), '-', ...
        'Color', myColorMatrix(trial*2, :), ...
        'LineWidth', 3, ...
        'MarkerFaceColor', myColorMatrix(trial*2, :), ...
        'MarkerEdgeColor', myColorMatrix(trial*2, :), ...
        'DisplayName', sprintf("Dataset %d", trial));
    
    r = gradient(s(:, 1));
    s_inf = linspace(min(s(:, 1)), max(s(:, 1)), 200)';
    s_def = s_inf;
    p_inf = zeros(200, 2);
    p_def = zeros(200, 2);
    for j=1:length(s(:, 1))
        [val, idx] = min(abs(s_inf - s(j, 1)));
        if r(j) > 0
            p_inf(idx, 1) = p_inf(idx, 1) + p(j, 1);
            p_inf(idx, 2) = p_inf(idx, 2) + 1;        
        else
            p_def(idx, 1) = p_def(idx, 1) + p(j, 1);
            p_def(idx, 2) = p_def(idx, 2) + 1;        
        end
    end
    
    A = [s_inf; flip(s_def)];
    B = [p_inf(:, 1)./p_inf(:,2); flip(p_def(:, 1)./p_def(:,2))];
    
    plot_ids(trial) = plot(A, B, '-', ...
        'Color', myColorMatrix(trial*2-1, :), ...
        'LineWidth', 1, ...
        'MarkerFaceColor', myColorMatrix(trial*2-1, :), ...
        'MarkerEdgeColor', myColorMatrix(trial*2-1, :), ...
        'DisplayName', sprintf("Dataset %d", trial));
    
    trial = temp;

    V = [V; s(:, 1)];
    Vdot = [Vdot; smooth(gradient(s(:, 1), t), 5)];
    P = [P; p(:, 1)];
    clearvars -except trial scaling_factor myColorMatrix plot_ids V Vdot P range
end
set(gcf, 'Color', 'w');
legend(plot_ids(range), {'$|\dot{v}|$ = 100 $mm^{3}/s$','$|\dot{v}|$ = 80 $mm^{3}/s$', '$|\dot{v}|$ = 60 $mm^{3}/s$', '$|\dot{v}|$ = 40 $mm^{3}/s$', '$|\dot{v}|$ = 20 $mm^{3}/s$'}, 'Location', 'northwest', 'Interpreter','latex');
% legend(plot_ids(1:3), {'standard, $|\dot{v}|$ = 100 $mm^{3}/s$', 'with air, $|\dot{v}|$ = 100 $mm^{3}/s$', 'Graphene, $|\dot{v}|$ = 35 $mm^{3}/s$'}, 'Location', 'northwest', 'Interpreter','latex');
% legend(flip(plot_ids(range)), {'$|\dot{v}|$ = 20 $mm^{3}/s$','$|\dot{v}|$ = 40 $mm^{3}/s$', '$|\dot{v}|$ = 60 $mm^{3}/s$', '$|\dot{v}|$ = 80 $mm^{3}/s$', '$|\dot{v}|$ = 100 $mm^{3}/s$'}, 'Location', 'northwest', 'Interpreter','latex');
% lengend 
xlabel("Volume, $v\ (mm^{3})$", 'Interpreter','latex'); 
ylabel("Pressure, $P\ (kPa)$", 'Interpreter','latex');
xlim([-50, 600]);

figure;
subplot(1,3,1); plot(V);
subplot(1,3,2); plot(Vdot);
subplot(1,3,3); plot(P);