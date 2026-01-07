clc;
clear all;
close all;

%% import data (stroke vs. pressure)
trial = 5;
temp1 = dir(append("set", num2str(trial), "_*"));
temp2 = dir(append(temp1(1).name, "\", "COM3*.txt"));
fileID2 = fopen(append(temp1(1).name, "\", temp2(1).name), "r"); append(temp1(1).name, "\", temp2(1).name)

% hr min sec flag pressure stroke cycle
data = fscanf(fileID2, "%d:%d:%d:%d -> F: %d P: %f, %f, %f d: %d, %d, %d cycle: %d\n", [12, Inf])';

[N, ~] = size(data);
t2 = 60*60*data(:, 1) + 60*data(:, 2) + data(:, 3) + 0.001*data(:, 4);
flag = data(:, 5);
p = data(:, 6:8);
s = data(:, 9:11);
cycle = data(:, 12);
clearvars data

%% general plot
figure;
subplot(1, 2, 1);
hold on;
plot(t2-t2(1), p(:, 1));
plot(t2-t2(1), p(:, 2));
plot(t2-t2(1), p(:, 3));
hold off;

subplot(1, 2, 2);
hold on;
plot(s(:, 1));
% plot(t2-t2(1), s(:, 2));
% plot(t2-t2(1), s(:, 3));
hold off;

%% stroke vs. pressure
figure;
hold on;
grid on;
plot(s(:, 1), p(:, 1));
plot(s(:, 2), p(:, 2));
plot(s(:, 3), p(:, 3));
title('Stroke vs. Pressure');
hold off;

%% Data treatment
n_inf = [0, 0, 0];
n_def = [0, 0, 0];
st = [0, 0, 0];
ed = [0, 0, 0];
sdot = zeros(N, 3);
% bias_a = 40;
% bias_b = 60;
bias_a = 8;
bias_b = 6;
for i=3:N    
    for j=1:3
        if(s(i, j) > s(i-1, j) && s(i-1, j) > s(i-2, j))
           if st(j) == 0
               st(j) = i;
           end
           ed(j) = i;               
        else
            if (st(j) ~= 0 && st(j) < ed(j))
                b = polyfit(t2(st(j):ed(j)), s(st(j):ed(j), j), 1);
                sdot(st(j):ed(j), j) = b(1);
                for k=(st(j)+bias_a):(ed(j)-bias_b)
                    n_inf(j) = n_inf(j) + 1;
                    inf_idx(n_inf(j), j) = k;
                end
            end
            st(j) = 0;
        end
    end
end
st = [0, 0, 0];
ed = [0, 0, 0];
for i=3:N    
    for j=1:3
        if(s(i, j) < s(i-1, j) && s(i-1, j) < s(i-2, j))
           if st(j) == 0
               st(j) = i;
           end
           ed(j) = i;
        else
            if (st(j) ~= 0 && st(j) < ed(j))
                b = polyfit(t2(st(j):ed(j)), s(st(j):ed(j), j), 1);
                sdot(st(j):ed(j), j) = b(1);
                for k=(st(j)+bias_a):(ed(j)-bias_b)
                    n_def(j) = n_def(j) + 1;
                    def_idx(n_def(j), j) = k;
                end
            end
            st(j) = 0;
        end
    end
end
% figure;
% hold on;
% plot(t2, s(:, 1));
% plot(t2, sdot(:, 1));
% hold off;

A = s(inf_idx(1:n_inf(1), 1), 1);
B = p(inf_idx(1:n_inf(1), 1), 1);
C = s(def_idx(1:n_def(1), 1), 1);
D = p(def_idx(1:n_def(1), 1), 1);

figure(99);
hold on;
% plot(A, B-3.8381*(6-trial), '.');
plot(C, D+3.0712*(6-trial), '.');
hold off;

% set 1 -> 18.712, -12.195
% set 2 -> 15.477, -12.2
% set 3 -> 11.587, -9.45
% set 4 -> 8.006, -6.133
% set 5 -> 4.857, -2.719

%% fitting
x_data = [];
y_data = [];
for i=1:5
    x = load(sprintf("data\\x%d.mat", i));
    y = load(sprintf("data\\y%d.mat", i));
    x_data = [x_data; x.A];
    y_data = [y_data; y.B - (3.5181*(6-i) + 1.1735)];
    clearvars x y
end
num_datasets = length(x_data);

z_data = [];
w_data = [];
for i=1:5
    z = load(sprintf("data2\\x%d.mat", i));
    w = load(sprintf("data2\\y%d.mat", i));
    z_data = [z_data; z.C];
    w_data = [w_data; w.D - (-3.176*(6-i) + 0.3145)];
    clearvars x y
end
num_datasets = length(z_data);

%{
% Define the model function
function y = model_function(params, x)
    a = params(1);
    b = params(2);
    y = a * (1 - exp(-b * x));
end

% Your datasets (cell arrays)
x_data = {x1, x2, x3};
y_data = {y1, y2, y3};
num_datasets = length(x_data);

% Initial parameter estimates
a0 = 1; % Initial guess for 'a'
b0 = 1; % Initial guess for 'b'
params_common = [a0, b0];

% Lower and upper bounds
lb = [0, 0]; % Parameters must be positive
ub = [Inf, Inf];

% Combine all data for fitting common parameters
x_all = [];
y_all = [];
for i = 1:num_datasets
    x_all = [x_all; x_data{i}];
    y_all = [y_all; y_data{i}];
end

% Initial offsets (can be zeros or estimated)
c_all = zeros(size(y_all));

% Fit common parameters
[params_common, resnorm] = lsqcurvefit(@(params, x) model_function(params, x), params_common, x_all, y_all - c_all, lb, ub);

% Extract fitted parameters
a_fitted = params_common(1);
b_fitted = params_common(2);

% Fit offsets for each dataset
c_fitted = zeros(num_datasets, 1);
for i = 1:num_datasets
    x_i = x_data{i};
    y_i = y_data{i};
    
    % Objective function for offset fitting
    offset_fun = @(c_i) sum((model_function([a_fitted, b_fitted], x_i) + c_i - y_i).^2);
    
    % Initial guess for offset
    c0_i = 0;
    
    % Fit offset
    c_fitted(i) = fmincon(offset_fun, c0_i, [], [], [], [], [], [], [], options);
end

% Plot results
figure;
hold on;
colors = {'r', 'g', 'b'};
for i = 1:num_datasets
    plot(x_data{i}, y_data{i}, [colors{i}, 'o']); % Plot data points
    y_model = model_function([a_fitted, b_fitted], x_data{i}) + c_fitted(i);
    plot(x_data{i}, y_model, colors{i}); % Plot fitted model
end
legend('Data1', 'Fit1', 'Data2', 'Fit2', 'Data3', 'Fit3');
xlabel('x');
ylabel('y');
title('Model Fitting with Offsets');
hold off;
%}

%% Plotting

inf_mdl = load("data\\fit.mat");
def_mdl = load("data2\\fit.mat");

figure;
hold on;
for i=1:20:n_inf(1)
    bla1 = plot(s(inf_idx(i, 1), 1), feval(inf_mdl.fittedmodel, s(inf_idx(i, 1), 1))+(3.5181*(6-trial) + 1.1735), 'o', 'Color', 'r', 'MarkerSize', 9);
end
for i=1:20:n_def(1)
    bla2 = plot(s(def_idx(i, 1), 1), max(feval(def_mdl.fittedmodel, s(def_idx(i, 1), 1))+(-3.176*(6-trial) + 0.3145), -12.2), 'x', 'Color', 'g', 'MarkerSize', 9);
end
bla3 = plot(s(:, 1), p(:, 1), 'Color', 'b', 'MarkerSize', 1);
hold off;
legend([bla1, bla2, bla3], {'inf', 'def', 'raw data'}, 'Location', 'northwest');