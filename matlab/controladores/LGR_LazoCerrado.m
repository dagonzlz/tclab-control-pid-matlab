clc
clear
close all

%% =========================================================
%  SIMULACION LGR DISCRETO EN LAZO CERRADO


%% Punto de operación

H1_OP = 75;      % [%]
H2_OP = 25;      % [%]
T1_OP = 55;      % [°C]

%% Planta continua identificada por System Identification

s = tf('s');

K_id  = 0.59923;
T1_id = 28.216;
T2_id = 2.5214;

P_s = K_id/((T1_id*s + 1)*(T2_id*s + 1));

%% Discretización de la planta

Ts = 1;                  % [s]
P_z = c2d(P_s, Ts, 'zoh');

%% Controlador discreto por LGR

z = tf('z', Ts);

K_lgr = 1.7693;
z0_lgr = 0.95;

C_z = K_lgr*(z - z0_lgr)/(z - 1);

%% Lazo cerrado

L_z = minreal(C_z*P_z);
Den = minreal(1 + L_z);

% Referencia a salida
Tyr = minreal(L_z/Den);

% Referencia a señal de control
Tur = minreal(C_z/Den);

% Perturbación en entrada de planta a salida
Tyd = minreal(P_z/Den);

% Perturbación en entrada de planta a señal de control
Tud = minreal(-L_z/Den);

% Sensibilidad
S = minreal(1/Den);

%% Perfil de simulación

t_final = 900;
t = 0:Ts:t_final;

t_ref_2 = 250;
t_ref_3 = 450;
t_dist  = 650;

% Referencia real: 75 -> 25 -> 55 °C
r_real = 75*ones(size(t));
r_real(t >= t_ref_2) = 25;
r_real(t >= t_ref_3) = 55;

% Referencia en desviación
r_dev = r_real - T1_OP;

% Perturbación equivalente en entrada de planta
Delta_d = -5;       % [% equivalente de H1]

d_dev = zeros(size(t));
d_dev(t >= t_dist) = Delta_d;

d_plot = d_dev;

%% Simulación

% Respuesta por referencia
y_r_dev = lsim(Tyr, r_dev, t);
u_r_dev = lsim(Tur, r_dev, t);

% Respuesta por perturbación
y_d_dev = lsim(Tyd, d_dev, t);
u_d_dev = lsim(Tud, d_dev, t);

% Superposición
y_total_dev = y_r_dev + y_d_dev;
u_total_dev = u_r_dev + u_d_dev;

% Variables reales
T1_real = T1_OP + y_total_dev;
H1_real = H1_OP + u_total_dev;

% Saturación visual
H1_sat = min(max(H1_real, 0), 100);

% Error
e = r_real(:) - T1_real(:);

%% Índices de desempeño

IAE = trapz(t, abs(e));
ISE = trapz(t, e.^2);
TVu = sum(abs(diff(H1_real)));

idx_dist = t >= t_dist;
desv_max_dist = max(abs(T1_real(idx_dist) - 55));

%% Step info del lazo cerrado unitario

info_lgr = stepinfo(Tyr);

%% Robustez

w = logspace(-4, pi/Ts, 3000);

[magS, ~] = bode(S, w);
magS = squeeze(magS);

[Ms, idxMs] = max(magS);
wMs = w(idxMs);
Ms_dB = 20*log10(Ms);

[Gm, Pm, Wcg, Wcp] = margin(L_z);

if isinf(Gm)
    Gm_dB = Inf;
else
    Gm_dB = 20*log10(Gm);
end

%% Mostrar resultados

fprintf('\n=============================================================\n');
fprintf('CONTROLADOR LGR DISCRETO - MODELO SYSTEM IDENTIFICATION\n');
fprintf('=============================================================\n');

fprintf('\n--- Planta continua ---\n');
fprintf('K     = %.5f\n', K_id);
fprintf('T1    = %.4f s\n', T1_id);
fprintf('T2    = %.4f s\n', T2_id);

fprintf('\n--- Tiempo de muestreo ---\n');
fprintf('Ts = %.4f s\n', Ts);

fprintf('\n--- Controlador LGR discreto ---\n');
fprintf('C(z) = %.4f (z - %.4f)/(z - 1)\n', K_lgr, z0_lgr);

fprintf('\n--- Step info referencia unitaria ---\n');
fprintf('Sobrepaso Mp = %.4f %%\n', info_lgr.Overshoot);
fprintf('Tiempo de asentamiento = %.4f s\n', info_lgr.SettlingTime);
fprintf('Tiempo pico = %.4f s\n', info_lgr.PeakTime);
fprintf('Valor pico = %.4f\n', info_lgr.Peak);

fprintf('\n--- Desempeño con perfil 75 -> 25 -> 55 ---\n');
fprintf('IAE = %.4f\n', IAE);
fprintf('ISE = %.4f\n', ISE);
fprintf('TVu = %.4f\n', TVu);
fprintf('H1 max = %.4f %%\n', max(H1_real));
fprintf('H1 min = %.4f %%\n', min(H1_real));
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

fprintf('\n--- Polos de lazo cerrado ---\n');
disp(pole(Tyr));

fprintf('\n--- Ceros de lazo cerrado ---\n');
disp(zero(Tyr));

fprintf('\n--- Estabilidad ---\n');
fprintf('Tyr estable: %d\n', isstable(Tyr));
fprintf('Tyd estable: %d\n', isstable(Tyd));
fprintf('S estable:   %d\n', isstable(S));

%% =========================================================
%  Gráfica principal
% =========================================================

figure('Name', 'LGR discreto - Lazo cerrado', 'Color', 'w');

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
title('Respuesta del sistema con controlador LGR discreto')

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

figure('Name', 'LGR discreto - Subplots', 'Color', 'w');

subplot(3,1,1)
plot(t, r_real, 'k--', 'LineWidth', 1.5); hold on
plot(t, T1_real, 'b', 'LineWidth', 2)
xline(t_ref_2, ':k', '75 -> 25')
xline(t_ref_3, ':k', '25 -> 55')
xline(t_dist, '--g', 'Perturbación aplicada')
xlabel('Tiempo [s]')
ylabel('T_1 [°C]')
title('LGR discreto: referencia y salida')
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
title('LGR discreto: señal de control')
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
%  Escalón unitario del lazo cerrado
% =========================================================

figure('Name', 'LGR discreto - Escalon unitario', 'Color', 'w');

step(Tyr, 200)
grid on
title('Respuesta ante escalón unitario del controlador LGR discreto')

%% =========================================================
%  Sensibilidad
% =========================================================

figure('Name', 'LGR discreto - Sensibilidad', 'Color', 'w');

semilogx(w, magS, 'b', 'LineWidth', 2); hold on
yline(Ms, 'r--', sprintf('M_s = %.3f', Ms), 'LineWidth', 1.5)

xlabel('Frecuencia [rad/s]')
ylabel('|S(j\omega)|')
title('LGR discreto: sensibilidad absoluta')
legend('|S(j\omega)|', 'M_s', 'Location', 'best')
grid on

%% =========================================================
%  Lugar geométrico de las raíces
% =========================================================

figure('Name', 'LGR discreto', 'Color', 'w');

rlocus(C_z*P_z)
grid on
title('Lugar geométrico de las raíces del sistema discreto')