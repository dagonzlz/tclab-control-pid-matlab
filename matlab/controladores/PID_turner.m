clc
clear
close all

%% =========================================================
%  CONTROLADOR PID TUNER 2GdL - LAZO CERRADO
%  MODELO SOPDT SYSTEM IDENTIFICATION TOOLBOX
%  REFERENCIA 75 -> 25 -> 55
% =========================================================

s = tf('s');

%% Punto de operación

H1_OP = 75;      % [%]
H2_OP = 25;      % [%]
T1_OP = 55;      % [°C]

%% Modelo identificado

K_id  = 0.59923;
T1_id = 28.216;
T2_id = 2.5214;
theta_id = 0;

P = K_id/((T1_id*s + 1)*(T2_id*s + 1));

%% Parámetros PID Tuner

Kp = 5.0753;
Ti = 16.4054;
Td = 1.8321;

Ki = Kp/Ti;
Kd = Kp*Td;

Tf = Td/10;

% Peso de referencia
% beta = 1   -> más agresivo
% beta = 0.2 -> más suave
beta = 0.2;

%% PID 2GdL

Cr = Kp*(beta + 1/(Ti*s));

Cy = Kp*(1 + 1/(Ti*s) + (Td*s)/(Tf*s + 1));

%% Lazo cerrado

L = minreal(Cy*P);
Den = minreal(1 + Cy*P);

Tyr = minreal((P*Cr)/Den);    % referencia a salida
Tur = minreal(Cr/Den);        % referencia a control

Tyd = minreal(P/Den);         % perturbación a salida
Tud = minreal(-(Cy*P)/Den);   % perturbación a control

S = minreal(1/Den);

%% Perfil de simulación

dt = 1;
t_final = 900;
t = 0:dt:t_final;

t_ref_2 = 250;
t_ref_3 = 450;
t_dist  = 650;

% Referencia real
r_real = 75*ones(size(t));
r_real(t >= t_ref_2) = 25;
r_real(t >= t_ref_3) = 55;

% Referencia en desviación
r_dev = r_real - T1_OP;

% Perturbación
Delta_d = -5;

d_dev = zeros(size(t));
d_dev(t >= t_dist) = Delta_d;

d_plot = d_dev;

%% Simulación

y_r_dev = lsim(Tyr, r_dev, t);
u_r_dev = lsim(Tur, r_dev, t);

y_d_dev = lsim(Tyd, d_dev, t);
u_d_dev = lsim(Tud, d_dev, t);

y_total_dev = y_r_dev + y_d_dev;
u_total_dev = u_r_dev + u_d_dev;

% Variables reales
T1_real = T1_OP + y_total_dev;
H1_real = H1_OP + u_total_dev;

% Saturación solo para visualizar límite físico
H1_sat = min(max(H1_real, 0), 100);

% Error
e = r_real(:) - T1_real(:);

%% Índices

IAE = trapz(t, abs(e));
ISE = trapz(t, e.^2);
TVu = sum(abs(diff(H1_real)));

idx_dist = t >= t_dist;
desv_max_dist = max(abs(T1_real(idx_dist) - 55));

%% Robustez

w = logspace(-4, 2, 3000);

[magS, ~] = bode(S, w);
magS = squeeze(magS);

[Ms, idxMs] = max(magS);
wMs = w(idxMs);

[Gm, Pm, Wcg, Wcp] = margin(L);

if isinf(Gm)
    Gm_dB = Inf;
else
    Gm_dB = 20*log10(Gm);
end

Ms_dB = 20*log10(Ms);

%% Resultados

fprintf('\n=============================================================\n');
fprintf('CONTROLADOR PID TUNER 2GdL - LAZO CERRADO\n');
fprintf('=============================================================\n');

fprintf('\n--- Modelo usado ---\n');
fprintf('K     = %.5f\n', K_id);
fprintf('T1    = %.4f s\n', T1_id);
fprintf('T2    = %.4f s\n', T2_id);
fprintf('Theta = %.4f s\n', theta_id);

fprintf('\n--- PID Tuner 2GdL ---\n');
fprintf('Kp   = %.4f\n', Kp);
fprintf('Ti   = %.4f s\n', Ti);
fprintf('Td   = %.4f s\n', Td);
fprintf('Tf   = %.4f s\n', Tf);
fprintf('Ki   = %.4f\n', Ki);
fprintf('Kd   = %.4f\n', Kd);
fprintf('beta = %.4f\n', beta);

fprintf('\n--- Desempeño ---\n');
fprintf('IAE = %.4f\n', IAE);
fprintf('ISE = %.4f\n', ISE);
fprintf('TVu = %.4f\n', TVu);
fprintf('H1 max = %.4f %%\n', max(H1_real));
fprintf('H1 min = %.4f %%\n', min(H1_real));

fprintf('\n--- Regulador ---\n');
fprintf('Desviacion maxima despues de perturbacion = %.4f °C\n', ...
    desv_max_dist);

fprintf('\n--- Robustez ---\n');
fprintf('Ms    = %.4f\n', Ms);
fprintf('Ms dB = %.4f dB\n', Ms_dB);
fprintf('w_Ms  = %.4f rad/s\n', wMs);
fprintf('GM    = %.4f\n', Gm);
fprintf('GM dB = %.4f dB\n', Gm_dB);
fprintf('PM    = %.4f deg\n', Pm);
fprintf('Wcg   = %.4f rad/s\n', Wcg);
fprintf('Wcp   = %.4f rad/s\n', Wcp);

fprintf('\n--- Fila para tabla comparativa ---\n');
fprintf('Controlador       Ms      IAE       ISE       TVu       Desv_dist\n');
fprintf('PID Tuner 2GdL  %7.3f  %8.3f  %8.3f  %8.3f  %8.3f\n', ...
    Ms, IAE, ISE, TVu, desv_max_dist);

%% =========================================================
%  Gráfica principal
% =========================================================

figure('Name', 'PID Tuner 2GdL - Lazo cerrado', 'Color', 'w');

yyaxis left
h_ref = plot(t, r_real, 'k--', 'LineWidth', 1.7); hold on
h_y = plot(t, T1_real, 'b--', 'LineWidth', 2.2);

ylabel('Temperatura T_1 [°C]')

ylim([min([r_real(:); T1_real(:)]) - 5, ...
      max([r_real(:); T1_real(:)]) + 5])

yyaxis right
h_u = plot(t, H1_real, 'r', 'LineWidth', 1.8); hold on
h_d = stairs(t, d_plot, 'g--', 'LineWidth', 2.0);

ylabel('H_1 [%] / d(t) [% equivalente]')

xline(t_ref_2, ':k', '75 -> 25', 'LineWidth', 1.1);
xline(t_ref_3, ':k', '25 -> 55', 'LineWidth', 1.1);
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.6);

ylim([min([H1_real(:); d_plot(:)]) - 10, ...
      max([H1_real(:); d_plot(:)]) + 10])

xlabel('Tiempo [s]')
title('Respuesta del sistema con PID Tuner 2GdL alrededor del punto 75-25-55')

legend([h_ref h_y h_u h_d], ...
       {'Referencia r(t)', ...
        'Salida T_1(t)', ...
        'H_1 solicitado', ...
        'Perturbación d(t)'}, ...
       'Location', 'best')

grid on

%% =========================================================
%  Subplots para informe
% =========================================================

figure('Name', 'PID Tuner 2GdL - Subplots', 'Color', 'w');

subplot(3,1,1)
plot(t, r_real, 'k--', 'LineWidth', 1.5); hold on
plot(t, T1_real, 'b', 'LineWidth', 2)
xline(t_ref_2, ':k', '75 -> 25')
xline(t_ref_3, ':k', '25 -> 55')
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('T_1 [°C]')
title('PID Tuner 2GdL: referencia y salida')
legend('Referencia r(t)', 'Salida T_1(t)', 'Location', 'best')
grid on

subplot(3,1,2)
plot(t, H1_real, 'r', 'LineWidth', 1.8); hold on
plot(t, H1_sat, 'k--', 'LineWidth', 1.2)
yline(100, 'k:', '100 %')
yline(0, 'k:', '0 %')
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('H_1 [%]')
title('PID Tuner 2GdL: señal de control')
legend('H_1 solicitado', 'H_1 saturado visual', 'Location', 'best')
grid on

subplot(3,1,3)
stairs(t, d_plot, 'g--', 'LineWidth', 2)
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('d(t) [%]')
title('Perturbación aplicada')
legend('Perturbación d(t)', 'Location', 'best')
grid on

%% =========================================================
%  Sensibilidad
% =========================================================

figure('Name', 'PID Tuner 2GdL - Sensibilidad', 'Color', 'w');

semilogx(w, magS, 'b', 'LineWidth', 2); hold on
yline(Ms, 'r--', sprintf('M_s = %.3f', Ms), 'LineWidth', 1.5)

xlabel('Frecuencia [rad/s]')
ylabel('|S(j\omega)|')
title('PID Tuner 2GdL: sensibilidad')
legend('|S(j\omega)|', 'M_s', 'Location', 'best')
grid on

%% =========================================================
%  Márgenes
% =========================================================

figure('Name', 'PID Tuner 2GdL - Márgenes', 'Color', 'w');
margin(L)
grid on
title('PID Tuner 2GdL: márgenes de estabilidad')