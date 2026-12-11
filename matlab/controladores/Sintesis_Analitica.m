clc
clear
close all

%% =========================================================
%  CONTROLADOR POR SINTESIS ANALITICA
%  CANCELACION DE POLOS PARA MODELO SOPDT
%  REFERENCIA 75 -> 25 -> 55
% 
% =========================================================

s = tf('s');

%% =========================================================
%  1. PUNTO DE OPERACION
% =========================================================

H1_OP = 75;      % Potencia del calefactor 1 [%]
H2_OP = 25;      % Potencia del calefactor 2 [%]
T1_OP = 55;      % Temperatura de operacion [°C]

%% =========================================================

K_id     = 0.59923;
T1_id    = 28.216;
T2_id    = 2.5214;
theta_id = 0;         

if T2_id > T1_id
    temp = T1_id;
    T1_id = T2_id;
    T2_id = temp;
end

T = T1_id;
a = T2_id/T1_id;
tau0 = theta_id/T;

% Aproximacion de Pade para el retardo
if theta_id > 0
    orden_pade = 3;
    [numD, denD] = pade(theta_id, orden_pade);
    Delay = tf(numD, denD);
else
    Delay = 1;
end

P = K_id*Delay/((T1_id*s + 1)*(T2_id*s + 1));

%% =========================================================
%  3. PARAMETRO DE DISENO DE LA SINTESIS ANALITICA
% =========================================================

Ms_deseado = 1.6;

k21 = 2.442 - 2.219*Ms_deseado + 0.515*Ms_deseado^2;
k22 = 10.518 - 8.990*Ms_deseado + 2.203*Ms_deseado^2;
k23 = 0.949 - 0.197*Ms_deseado;

tau_c_min = k21 + k22*a^k23;
tau_c_max = 1.25 + 2.25*a;


tau_c = 0.8;

% Si el valor elegido queda fuera de rango, se ajusta automaticamente.
if tau_c < tau_c_min
    tau_c = tau_c_min;
end

if tau_c > tau_c_max
    tau_c = tau_c_max;
end

%% =========================================================
%  4. SINTONIZACION POR CANCELACION DE POLOS
% =========================================================

tau_i_num = (21*tau_c + 10*tau0)*((1 + a)*tau0 + a) ...
            - tau_c^2*(tau_c + 12*tau0);

tau_i_den = 10*(1 + a)*tau0 + 10*a + 10*tau0^2;

tau_i = tau_i_num/tau_i_den;

den_Kp = 21*tau_c + 10*tau0 - 10*tau_i;

Kp = (10*tau_i)/(K_id*den_Kp);

tau_d = (12*tau_c^2 + 10*tau_i*tau0 ...
        - (1 + a)*(21*tau_c + 10*tau0 - 10*tau_i)) ...
        /(10*tau_i);

Ti = tau_i*T;
Td = tau_d*T;

beta = min(tau_c/tau_i, 1);
gamma = 0;

%% =========================================================
%  5. VALIDACION DE PARAMETROS
% =========================================================

if Kp <= 0 || isnan(Kp) || isinf(Kp)
    error('Kp no valido. Revise tau_c, tau0 y el modelo.');
end

if Ti <= 0 || isnan(Ti) || isinf(Ti)
    error('Ti no valido. Revise tau_c, tau0 y el modelo.');
end

if Td < 0 || isnan(Td) || isinf(Td)
    error('Td no valido. El tau_c elegido genera Td negativo. Pruebe tau_c = 0.6, 0.7 u 0.8.');
end

if beta < 0 || beta > 1 || isnan(beta) || isinf(beta)
    error('Beta no valido. Revise tau_c y tau_i.');
end

% Filtro derivativo
if Td > 0
    Tf = Td/10;
else
    Tf = 0;
end

% Ganancias equivalentes para reportar
Ki = Kp/Ti;
Kd = Kp*Td;

%% =========================================================
%  6. PID INDUSTRIAL / 2 GRADOS DE LIBERTAD
% =========================================================

Cr = Kp*(beta + 1/(Ti*s));

if Td > 0
    Cy = Kp*(1 + 1/(Ti*s) + (Td*s)/(Tf*s + 1));
else
    Cy = Kp*(1 + 1/(Ti*s));
end

%% =========================================================
%  7. FUNCIONES DE LAZO CERRADO
% =========================================================

L = minreal(Cy*P);
Den = minreal(1 + P*Cy);

% Referencia a salida
Tyr = minreal((P*Cr)/Den);

% Referencia a señal de control
Tur = minreal(Cr/Den);

% Sensibilidad
S = minreal(1/Den);

% Perturbacion equivalente en entrada de planta a salida
Tyd = minreal(P/Den);

% Perturbacion equivalente en entrada de planta a señal de control
Tud = minreal(-(Cy*P)/Den);

%% =========================================================
%  8. PERFIL DE SIMULACION
% =========================================================

dt = 1;
t_final = 900;
t = 0:dt:t_final;

% Tiempos de cambio
t_ref_1 = 0;       % referencia inicial 75 °C
t_ref_2 = 250;     % baja a 25 °C
t_ref_3 = 450;     % sube a 55 °C
t_dist  = 650;     % entra perturbacion


r_real = 75*ones(size(t));
r_real(t >= t_ref_2) = 25;
r_real(t >= t_ref_3) = 55;

% Variable de desviacion respecto a T1_OP = 55 °C
r_dev = r_real - T1_OP;


Delta_d = -5;             
d_dev = zeros(size(t));
d_dev(t >= t_dist) = Delta_d;

% Perturbacion para graficar directamente desde 0
d_plot = d_dev;

%% =========================================================
%  9. SIMULACION TOTAL
% =========================================================

% Respuesta debida a la referencia
y_r_dev = lsim(Tyr, r_dev, t);
u_r_dev = lsim(Tur, r_dev, t);

% Respuesta debida a la perturbacion
y_d_dev = lsim(Tyd, d_dev, t);
u_d_dev = lsim(Tud, d_dev, t);

% Superposicion lineal
y_total_dev = y_r_dev + y_d_dev;
u_total_dev = u_r_dev + u_d_dev;

% Variables reales
y_total_real = T1_OP + y_total_dev;
u_total_real = H1_OP + u_total_dev;

% Saturacion fisica visual
u_total_sat = min(max(u_total_real, 0), 100);

% Error total
e_total = r_real(:) - y_total_real(:);

%% =========================================================
%  10. INDICES DE DESEMPENO
% =========================================================

IAE_total = trapz(t, abs(e_total));
ISE_total = trapz(t, e_total.^2);
TVu_total = sum(abs(diff(u_total_real)));

% Evaluacion del ultimo cambio de referencia: 25 -> 55 °C
idx_final_step = (t >= t_ref_3) & (t < t_dist);

t_win = t(idx_final_step) - t_ref_3;
y_win = y_total_real(idx_final_step);

ref_final = 55;
ref_initial = 25;
Delta_final = ref_final - ref_initial;

% Sobrepaso del ultimo cambio
Mpn_final = max(0, (max(y_win) - ref_final)/abs(Delta_final)*100);

% Tiempo de asentamiento 2 %
tol_2 = 0.02*abs(Delta_final);
idx_out = find(abs(y_win - ref_final) > tol_2, 1, 'last');

if isempty(idx_out)
    ta2_final = 0;
elseif idx_out < length(t_win)
    ta2_final = t_win(idx_out + 1);
else
    ta2_final = NaN;
end

% Desviacion maxima despues de la perturbacion
idx_dist = t >= t_dist;
max_desv_dist = max(abs(y_total_real(idx_dist) - ref_final));

%% =========================================================
%  11. ROBUSTEZ
% =========================================================

w = logspace(-4, 2, 3000);

[magS, ~] = bode(S, w);
magS = squeeze(magS);

[Ms, idxMs] = max(magS);
wMs = w(idxMs);
Ms_dB = 20*log10(Ms);

[Gm, Pm, Wcg, Wcp] = margin(L);

if isinf(Gm)
    Gm_dB = Inf;
else
    Gm_dB = 20*log10(Gm);
end

%% =========================================================
%  12. MOSTRAR RESULTADOS
% =========================================================

fprintf('\n=============================================================\n');
fprintf('CONTROLADOR POR SINTESIS ANALITICA - CANCELACION DE POLOS\n');
fprintf('REFERENCIA 75 -> 25 -> 55\n');
fprintf('=============================================================\n');

fprintf('\n--- Punto de operacion ---\n');
fprintf('H1_OP = %.2f %%\n', H1_OP);
fprintf('H2_OP = %.2f %%\n', H2_OP);
fprintf('T1_OP = %.2f °C\n', T1_OP);

fprintf('\n--- Planta SOPDT usada ---\n');
fprintf('K     = %.5f °C/%%\n', K_id);
fprintf('T     = %.5f s\n', T);
fprintf('a     = %.5f\n', a);
fprintf('T1    = %.5f s\n', T1_id);
fprintf('T2    = %.5f s\n', T2_id);
fprintf('Theta = %.5f s\n', theta_id);
fprintf('tau0  = %.5f\n', tau0);

fprintf('\n--- Parametro de diseño ---\n');
fprintf('Ms deseado     = %.5f\n', Ms_deseado);
fprintf('tau_c_min      = %.5f\n', tau_c_min);
fprintf('tau_c_max      = %.5f\n', tau_c_max);
fprintf('tau_c elegido  = %.5f\n', tau_c);

fprintf('\n--- Parametros PID 2GdL por sintesis analitica ---\n');
fprintf('Kp    = %.5f\n', Kp);
fprintf('Ti    = %.5f s\n', Ti);
fprintf('Td    = %.5f s\n', Td);
fprintf('Tf    = %.5f s\n', Tf);
fprintf('Ki    = %.5f\n', Ki);
fprintf('Kd    = %.5f\n', Kd);
fprintf('beta  = %.5f\n', beta);
fprintf('gamma = %.5f\n', gamma);

fprintf('\n--- Perfil de referencia ---\n');
fprintf('r(t) = 75 °C desde t = %.1f s\n', t_ref_1);
fprintf('r(t) = 25 °C desde t = %.1f s\n', t_ref_2);
fprintf('r(t) = 55 °C desde t = %.1f s\n', t_ref_3);

fprintf('\n--- Perturbacion ---\n');
fprintf('d(t) = 0 antes de t = %.1f s\n', t_dist);
fprintf('d(t) = %.2f %% equivalente de H1 desde t = %.1f s\n', Delta_d, t_dist);

fprintf('\n--- Desempeno total ---\n');
fprintf('IAE_total = %.4f °C*s\n', IAE_total);
fprintf('ISE_total = %.4f °C^2*s\n', ISE_total);
fprintf('TVu_total = %.4f %%\n', TVu_total);
fprintf('u_max     = %.4f %%\n', max(u_total_real));
fprintf('u_min     = %.4f %%\n', min(u_total_real));

fprintf('\n--- Ultimo cambio de referencia: 25 °C -> 55 °C ---\n');
fprintf('Mpn_final = %.4f %%\n', Mpn_final);
fprintf('ta2_final = %.4f s\n', ta2_final);

fprintf('\n--- Despues de perturbacion ---\n');
fprintf('Max desviacion respecto a 55 °C = %.4f °C\n', max_desv_dist);

fprintf('\n--- Robustez ---\n');
fprintf('Ms real  = %.4f\n', Ms);
fprintf('Ms dB    = %.4f dB\n', Ms_dB);
fprintf('w_Ms     = %.5f rad/s\n', wMs);
fprintf('GM       = %.4f\n', Gm);
fprintf('GM dB    = %.4f dB\n', Gm_dB);
fprintf('PM       = %.4f deg\n', Pm);
fprintf('Wcg      = %.5f rad/s\n', Wcg);
fprintf('Wcp      = %.5f rad/s\n', Wcp);

fprintf('\n--- Fila para tabla comparativa ---\n');
fprintf('Controlador              Ms      IAE_total   TVu_total   Mpn_final   ta2_final   Desv_dist\n');
fprintf('Sintesis analitica    %7.3f  %10.3f  %10.3f  %10.3f  %10.3f  %10.3f\n', ...
        Ms, IAE_total, TVu_total, Mpn_final, ta2_final, max_desv_dist);

%% =========================================================
%  13. GRAFICA PRINCIPAL CORREGIDA
% =========================================================
% Misma dinamica de colores:
% - Referencia r(t): negro punteado
% - Salida T1(t): azul punteado
% - H1 solicitado: rojo
% - Perturbacion d(t): verde punteado

figure('Name', 'Sintesis analitica - Grafica principal', 'Color', 'w');

yyaxis left
h_ref = plot(t, r_real, 'k--', 'LineWidth', 1.7); hold on
h_y = plot(t, y_total_real, 'b--', 'LineWidth', 2.2);
ylabel('Temperatura T_1 [°C]')

ylim([min([r_real(:); y_total_real(:)]) - 5, ...
      max([r_real(:); y_total_real(:)]) + 5])

yyaxis right
h_u = plot(t, u_total_real, 'r', 'LineWidth', 1.8); hold on

% Perturbacion graficada desde 0
h_d = stairs(t, d_plot, 'g--', 'LineWidth', 2.0);

ylabel('H_1 [%] / d(t) [% equivalente]')

% Lineas verticales de eventos
xline(t_ref_2, ':k', '75 -> 25', 'LineWidth', 1.1);
xline(t_ref_3, ':k', '25 -> 55', 'LineWidth', 1.1);
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.6);

% Eje derecho ajustado para que se vea H1 y d(t)
ylim([min([u_total_real(:); d_plot(:)]) - 10, ...
      max([u_total_real(:); d_plot(:)]) + 10])

xlabel('Tiempo [s]')
title('Respuesta del sistema con síntesis analítica alrededor del punto 75-25-55')

legend([h_ref h_y h_u h_d], ...
       {'Referencia r(t)', ...
        'Salida T_1(t)', ...
        'H_1 solicitado', ...
        'Perturbación d(t)'}, ...
       'Location', 'best')

grid on

%% =========================================================
%  14. GRAFICA EN SUBPLOTS
% =========================================================

figure('Name', 'Sintesis analitica - Subplots informe', 'Color', 'w');

subplot(3,1,1)
plot(t, r_real, 'k--', 'LineWidth', 1.5); hold on
plot(t, y_total_real, 'b', 'LineWidth', 2)
xline(t_ref_2, ':k', '75 -> 25')
xline(t_ref_3, ':k', '25 -> 55')
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.5)
xlabel('Tiempo [s]')
ylabel('T_1 [°C]')
title('Síntesis analítica: referencia y salida')
legend('Referencia r(t)', 'Salida T_1(t)', 'Location', 'best')
grid on

subplot(3,1,2)
plot(t, u_total_real, 'r', 'LineWidth', 1.8); hold on
plot(t, u_total_sat, 'k--', 'LineWidth', 1.2)
yline(100, 'k:', '100 %')
yline(0, 'k:', '0 %')
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.5)
xlabel('Tiempo [s]')
ylabel('H_1 [%]')
title('Síntesis analítica: señal de control')
legend('H_1 solicitado', 'H_1 saturado visual', 'Location', 'best')
grid on

subplot(3,1,3)
stairs(t, d_plot, 'g--', 'LineWidth', 2)
xline(t_dist, '--g', 'Perturbación aplicada', 'LineWidth', 1.5)
xlabel('Tiempo [s]')
ylabel('d(t) [%]')
title('Perturbación equivalente aplicada desde 0')
legend('Perturbación d(t)', 'Location', 'best')
grid on

%% =========================================================
%  15. SENSIBILIDAD
% =========================================================

figure('Name', 'Sintesis analitica - Sensibilidad', 'Color', 'w');

semilogx(w, magS, 'b', 'LineWidth', 2); hold on
yline(Ms, 'r--', sprintf('M_s = %.3f', Ms), 'LineWidth', 1.5)

xlabel('Frecuencia [rad/s]')
ylabel('|S(j\omega)|')
title('Síntesis analítica: sensibilidad absoluta')
legend('|S(j\omega)|', 'M_s', 'Location', 'best')
grid on

%% =========================================================
%  16. MARGENES DE ESTABILIDAD
% =========================================================

figure('Name', 'Sintesis analitica - Margenes de estabilidad', 'Color', 'w');
margin(L)
grid on
title('Síntesis analítica: diagrama de Bode de L(s) = C_y(s)P(s)')

%% =========================================================
%  17. POLOS Y CEROS
% =========================================================

fprintf('\n--- Polos de lazo cerrado ---\n');
disp(pole(Tyr));

fprintf('\n--- Ceros de lazo cerrado servo ---\n');
disp(zero(Tyr));

fprintf('\n--- Estabilidad ---\n');
fprintf('Tyr estable: %d\n', isstable(Tyr));
fprintf('Tyd estable: %d\n', isstable(Tyd));
fprintf('S estable:   %d\n', isstable(S));