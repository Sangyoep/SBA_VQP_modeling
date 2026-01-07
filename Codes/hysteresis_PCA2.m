clc;
clear all;
close all;

scaling_factor = 1/800*2*pi*4.62*4.62/4; % stroke to mm^3

V = [];
Vdot = [];
Vdot2 = [];
P = [];
range = [1,2,3,4,5];
for trial = range
    temp1 = dir(append("set", num2str(trial), "_*"));
    temp2 = dir(append(temp1(1).name, "\", "COM3*.txt"));
    fileID2 = fopen(append(temp1(1).name, "\", temp2(1).name), "r"); append(temp1(1).name, "\", temp2(1).name)
    data = fscanf(fileID2, "%d:%d:%d:%d -> F: %d P: %f, %f, %f d: %d, %d, %d cycle: %d\n", [12, Inf])';

    [N, ~] = size(data);
    t = 60*60*data(:, 1) + 60*data(:, 2) + data(:, 3) + 0.001*data(:, 4);
    p = data(:, 6:8);
    s = data(:, 9:11) * scaling_factor;    
    sdot = gradient(s(:, 1), t);
    sdot2 = gradient(sdot(:, 1), t);

    V = [V; s(:, 1)];
    % Vdot = [Vdot; smooth(sdot, 5)];
    Vdot = [Vdot; sdot];
    % Vdot2 = [Vdot2; smooth(sdot2, 5)];
    Vdot2 = [Vdot2; sdot2];
    P = [P; p(:, 1)];
    clearvars -except trial scaling_factor V Vdot Vdot2 P range
end

X = [V, Vdot, Vdot2, P];
[coeff3,score3,latent3,tsquared3,explained3,mu3] = pca((X - mean(X)) ./ std(X));

% Assuming pressure and volume are column vectors
r_pv = corrcoef(X(:, 4), X(:, 1));  % Returns correlation matrix
disp(['Correlation between Pressure and Volume: ', num2str(r_pv(1,2))]);
r_pr = corrcoef(X(:, 4), X(:, 2));  % Returns correlation matrix
disp(['Correlation between Pressure and Rate: ', num2str(r_pr(1,2))]);
r_pa = corrcoef(X(:, 4), X(:, 3));  % Returns correlation matrix
disp(['Correlation between Pressure and Acc: ', num2str(r_pa(1,2))]);