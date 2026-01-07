A = [];
B = [];
A2 = zeros(5, 501);
B2 = zeros(5, 501);
idx = 1;
for i=1:15    
    A = [A; squeeze(data_all(i, 1, (N_all(i)-500):N_all(i)))];
    B = [B; squeeze(data_all(i, 2, (N_all(i)-500):N_all(i)))];

    A2(idx, :) = A2(idx, :) + squeeze(data_all(i, 1, (N_all(i)-500):N_all(i)))';
    B2(idx, :) = squeeze(data_all(i, 2, (N_all(i)-500):N_all(i)))';
    if mod(i, 3) == 0
        idx = idx + 1;
    end
end

A3 = [];
B3 = [];
A3 = [A2(1, :)'; A2(2, :)'; A2(3, :)'; A2(4, :)'; A2(5, :)'];
B3 = [B2(1, :)'; B2(2, :)'; B2(3, :)'; B2(4, :)'; B2(5, :)'];

A4 = [];
B4 = [];
A4 = A3;
p = 5;
for i=1:p
    A4 = [A4 circshift(A3, i)];
end
B4 = B3;
A4([1:5, (1:5)+501, (1:5)+1002, (1:5)+1503, (1:5)+2004], :) = [];
B4([1:5, (1:5)+501, (1:5)+1002, (1:5)+1503, (1:5)+2004]) = [];

figure;
res = B4(1:end) - force_predict_NN(A4(1:end, :));
plot(B4(1:end) - force_predict_NN(A4(1:end, :)));

%%

newA = [];
newB = [];
st = 186;

newA = squeeze(data_all(1, 1, st:N_all(1))) + squeeze(data_all(2, 1, st:N_all(2))) + squeeze(data_all(3, 1, st:N_all(3)));
newB = squeeze(data_all(1, 2, st:N_all(1)));

newA = [newA circshift(newA, 1) circshift(newA, 2) circshift(newA, 3) circshift(newA, 4) circshift(newA, 5)]
newA(1:5, :) = [];
newB(1:5) = [];

F_pred = zeros(length(time), 1);
F_pred(st+5:N_all(1)) = force_predict_NN(newA);

%%

time = linspace(0, 30, length(F));
f1 = figure;
% f1.Position = [100 100 600 300];
% f1.Position = [100 100 400 700];
f1.Position = [100 100 300 600];
set(gcf, 'Color', 'w');
subplot(4, 1, 1);
hold on; grid on; box on;
plot(time, p1, 'LineWidth', 1.8); plot(time, p1_pred, 'r--', 'LineWidth', 1.2);
xlabel("time ($s$)", 'Interpreter', 'latex'); ylabel('pressure, $P_{1}\ (kPa)$', 'Interpreter', 'latex'); xlim([0 20]); ylim([0 75]); yticks([0, 25, 50, 75]);
 % legend(["measured pressure", "predicted pressure"], 'location', 'northoutside', 'NumColumns', 1);
subplot(4, 1, 2);
hold on; grid on; box on;
plot(time, p2, 'LineWidth', 1.8); plot(time, p2_pred, 'r--', 'LineWidth', 1.2);
xlabel("time ($s$)", 'Interpreter', 'latex'); ylabel("pressure, $P_{2}\ (kPa)$", 'Interpreter', 'latex'); xlim([0 20]); ylim([0 75]); yticks([0, 25, 50, 75]);
subplot(4, 1, 3);
hold on; grid on; box on;
plot(time, p3, 'LineWidth', 1.8); plot(time, p3_pred, 'r--', 'LineWidth', 1.2);
xlabel("time ($s$)", 'Interpreter', 'latex'); ylabel("pressure, $P_{3}\ (kPa)$", 'Interpreter', 'latex'); xlim([0 20]); ylim([0 75]); yticks([0, 25, 50, 75]);
subplot(4, 1, 4);
hold on; grid on; box on;
% [0.4940 0.1840 0.5560]
plot(time, F, 'LineWidth', 1.8, 'color', [0, 0.35, 0.35]); plot(time, F_pred, '--', 'LineWidth', 1.2, 'Color', [255, 67, 0]/255);
xlabel("time ($s$)", 'Interpreter', 'latex'); ylabel("force ($N$)", 'Interpreter', 'latex'); xlim([0 20]); ylim([0 2]); yticks([0, 0.5, 1, 1.5, 2]);
% legend(["measured force", "predicted force"], 'location', 'northoutside', 'NumColumns', 1);
% plot(time, F);
% plot(time, F_pred);
% plot(F);