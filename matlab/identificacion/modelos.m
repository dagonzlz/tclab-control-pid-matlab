clc
clear
close all

%% =========================================================
%  DATOS EXPERIMENTALES DEL ARDUINO
% =========================================================
datos = readtable('tclab_dyn_data1_75_25_55.csv');

t = datos.Time(:);
u = datos.H1(:);
y_real = datos.T1(:);

% Ordenar por seguridad
[t, idx_sort] = sort(t);
u = u(idx_sort);
y_real = y_real(idx_sort);

% Eliminar tiempos repetidos si existieran
[t, idx_unique] = unique(t, 'stable');
u = u(idx_unique);
y_real = y_real(idx_unique);

% Tiempo de muestreo experimental
Ts = median(diff(t));

% lsim necesita tiempo uniformemente espaciado
dt = diff(t);

if max(abs(dt - Ts)) > 1e-6
    warning('El tiempo no es perfectamente uniforme. Se interpola a una malla uniforme para lsim.');

    t_uniform = (t(1):Ts:t(end))';
    u_uniform = interp1(t, u, t_uniform, 'previous', 'extrap');
    y_uniform = interp1(t, y_real, t_uniform, 'linear', 'extrap');

    t = t_uniform;
    u = u_uniform;
    y_real = y_uniform;

    Ts = median(diff(t));
end

%% =========================================================
%  DETECCIÓN GLOBAL DE ESCALONES Y OFFSETS
% =========================================================
idx_steps_global = detectar_escalones(u);
idx_step_global = idx_steps_global(1);
t_step_global = t(idx_step_global);

% Offset antes del primer escalón
n_offset = min(10, idx_step_global - 1);

if n_offset < 3
    idx_offset = 1:max(1, idx_step_global - 1);
else
    idx_offset = idx_step_global-n_offset:idx_step_global-1;
end

u_0 = mean(u(idx_offset));
y_0 = mean(y_real(idx_offset));

% Variables de desviación
u_dev = u - u_0;
y_dev = y_real - y_0;

s = tf('s');

%% =========================================================
%  MODELO SYSTEM IDENTIFICATION TOOLBOX - SEGUNDO ORDEN
% =========================================================


K_id = 0.59923;
T1_id = 28.216;
T2_id = 2.5214;
theta_id = 0;

planta_ID = K_id/((T1_id*s + 1)*(T2_id*s + 1));
planta_ID.InputDelay = theta_id;

%% =========================================================
%  MODELO DISCRETO POR MÍNIMOS CUADRADOS - ARX ORDEN 2
% =========================================================
% Estructura:
%
% y(k) = a1*y(k-1) + a2*y(k-2)
%      + b1*u(k-nk) + b2*u(k-nk-1)
%
% Modelo ARX(2,2,nk)

idx_steps_LS = idx_steps_global;

idx_step_LS = idx_steps_LS(1);
t_step_LS = t(idx_step_LS);

% Fin del primer escalón: antes del siguiente cambio de entrada
if length(idx_steps_LS) >= 2
    idx_end_LS = idx_steps_LS(2) - 1;
else
    idx_end_LS = find(t <= t(1) + 200, 1, 'last');
end

if isempty(idx_end_LS)
    idx_end_LS = length(t);
end

if idx_end_LS <= idx_step_LS + 20
    idx_end_LS = find(t <= t(1) + 200, 1, 'last');
end

if isempty(idx_end_LS)
    idx_end_LS = length(t);
end

% Ventana de identificación: primer escalón completo
idx_est = 1:idx_end_LS;

t_est = t(idx_est);
u_est = u_dev(idx_est);
y_est = y_dev(idx_est);

% Probar varios retardos nk y seleccionar el mejor
nk_vec = 1:12;

mejor_ISE = inf;
mejor_ISE_sin_estabilidad = inf;
modelo_encontrado = false;

for nk = nk_vec

    [Theta_temp, yhat_temp, yval_temp] = estima_arx22(y_est, u_est, nk);

    a1_temp = Theta_temp(1);
    a2_temp = Theta_temp(2);
    b1_temp = Theta_temp(3);
    b2_temp = Theta_temp(4);

    polos_temp = roots([1 -a1_temp -a2_temp]);

    error_temp = yval_temp - yhat_temp;
    ISE_temp = sum(error_temp.^2)*Ts;

    % Guardar también el mejor aunque sea inestable
    if ISE_temp < mejor_ISE_sin_estabilidad
        mejor_ISE_sin_estabilidad = ISE_temp;
        mejor_nk_sin_estabilidad = nk;
        Theta_LS_sin_estabilidad = Theta_temp;
    end

    % Preferir modelos estables
    if max(abs(polos_temp)) >= 1
        continue
    end

    if ISE_temp < mejor_ISE
        mejor_ISE = ISE_temp;
        mejor_nk = nk;
        Theta_LS = Theta_temp;
        yhat_est_LS = yhat_temp;
        yval_est_LS = yval_temp;
        modelo_encontrado = true;
    end
end


if ~modelo_encontrado
    warning('Todos los modelos ARX probados salieron inestables. Se usará el de menor ISE para revisar resultados.');

    mejor_nk = mejor_nk_sin_estabilidad;
    Theta_LS = Theta_LS_sin_estabilidad;

    [Theta_LS, yhat_est_LS, yval_est_LS] = estima_arx22(y_est, u_est, mejor_nk);
end

% Parámetros finales ARX(2,2,nk)
a1_LS = Theta_LS(1);
a2_LS = Theta_LS(2);
b1_LS = Theta_LS(3);
b2_LS = Theta_LS(4);
nk_LS = mejor_nk;

% Función de transferencia discreta en z^-1:
%
% P(z) = (b1*z^-nk + b2*z^-(nk+1)) /
%        (1 - a1*z^-1 - a2*z^-2)

num_LS = [zeros(1,nk_LS), b1_LS, b2_LS];
den_LS = [1, -a1_LS, -a2_LS];

planta_LS = tf(num_LS, den_LS, Ts, 'Variable', 'z^-1');

%% =========================================================
%  MODELO POR ALFARO 123C CORREGIDO
% =========================================================
% Los tiempos t25 y t75 se obtienen con el tiempo Arduino,
% pero para calcular T y L se restan respecto al instante real
% del escalón:
%
% t1 = t25_abs - t_step
% t2 = t75_abs - t_step

duracion_ident = 200;

idx_alf = t >= t(1) & t <= t(1) + duracion_ident;

t_alf = t(idx_alf);
u_alf = u(idx_alf);
y_alf = y_real(idx_alf);

t_alf = t_alf(:);
u_alf = u_alf(:);
y_alf = y_alf(:);

% Detectar cambios de entrada
idx_cambios_filtrados = detectar_escalones(u_alf);

idx_step_alf = idx_cambios_filtrados(1);
t_step_alf = t_alf(idx_step_alf);

% Si hay segundo cambio, el primer escalón termina antes de ese cambio
if length(idx_cambios_filtrados) >= 2
    idx_fin_tramo_alf = idx_cambios_filtrados(2) - 1;
else
    idx_fin_tramo_alf = length(t_alf);
end

% Seguridad si el tramo queda muy corto
if idx_fin_tramo_alf <= idx_step_alf + 20
    idx_fin_tramo_alf = length(t_alf);
end

t_fin_tramo_alf = t_alf(idx_fin_tramo_alf);

% Zona inicial antes del escalón
n_ini = min(10, idx_step_alf - 1);

if n_ini < 3
    idx_ini_alf = 1:max(1, idx_step_alf - 1);
else
    idx_ini_alf = idx_step_alf-n_ini:idx_step_alf-1;
end

y0_alf = promedio_robusto(y_alf(idx_ini_alf));
u0_alf = promedio_robusto(u_alf(idx_ini_alf));

% Zona final estable del primer escalón
n_tramo_alf = idx_fin_tramo_alf - idx_step_alf + 1;
n_fin = min(30, max(8, floor(0.15*n_tramo_alf)));

idx_fin_alf = max(idx_step_alf+1, idx_fin_tramo_alf-n_fin+1):idx_fin_tramo_alf;

yf_alf = promedio_robusto(y_alf(idx_fin_alf));
uf_alf = promedio_robusto(u_alf(idx_fin_alf));

Dy = yf_alf - y0_alf;
Du = uf_alf - u0_alf;

if abs(Du) < 1e-9
    error('El cambio de entrada Du es casi cero. Revise la detección del escalón.');
end

K_alf = Dy/Du;

% Puntos Alfaro: 25% y 75%
y25 = y0_alf + 0.25*Dy;
y75 = y0_alf + 0.75*Dy;

idx_resp_alf = idx_step_alf:idx_fin_tramo_alf;

t_resp_alf = t_alf(idx_resp_alf);
y_resp_alf = y_alf(idx_resp_alf);

% Suavizado leve solo para detectar cruces
y_resp_alf_suave = movmean(y_resp_alf, 5);

% Cruces absolutos en tiempo Arduino
t25_abs = cruce_interp(t_resp_alf, y_resp_alf_suave, y25, Dy);
t75_abs = cruce_interp(t_resp_alf, y_resp_alf_suave, y75, Dy);

% Tiempos relativos al instante real del escalón
t1 = t25_abs - t_step_alf;
t2 = t75_abs - t_step_alf;

% Constantes Alfaro 123C
a = 0.910;
b = 1.262;

tau_alf = a*(t2 - t1);
theta_alf = b*t1 + (1 - b)*t2;

if theta_alf < 0
    warning('Theta de Alfaro salió negativo. Se ajusta a cero.');
    theta_alf = 0;
end

planta_Alfaro = K_alf/(tau_alf*s + 1);
planta_Alfaro.InputDelay = theta_alf;

%% =========================================================
%  MODELO POR SMITH CORREGIDO
% =========================================================
% Smith usa los puntos 28.3% y 63.2%.
% También se restan respecto al instante real del escalón.

t_smith = t_alf;
u_smith = u_alf;
y_smith = y_alf;

idx_step_smith = idx_step_alf;
idx_fin_tramo_smith = idx_fin_tramo_alf;

t_step_smith = t_step_alf;
t_fin_tramo_smith = t_fin_tramo_alf;

% Mismos valores iniciales y finales del primer escalón
y0_smith = y0_alf;
yf_smith = yf_alf;

u0_smith = u0_alf;
uf_smith = uf_alf;

Dy_smith = yf_smith - y0_smith;
Du_smith = uf_smith - u0_smith;

if abs(Du_smith) < 1e-9
    error('El cambio de entrada Du_smith es casi cero. Revise la detección del escalón.');
end

K_smith = Dy_smith/Du_smith;

% Puntos Smith
y283 = y0_smith + 0.283*Dy_smith;
y632 = y0_smith + 0.632*Dy_smith;

idx_resp_smith = idx_step_smith:idx_fin_tramo_smith;

t_resp_smith = t_smith(idx_resp_smith);
y_resp_smith = y_smith(idx_resp_smith);

% Suavizado leve solo para encontrar cruces
y_resp_smith_suave = movmean(y_resp_smith, 5);

% Cruces absolutos en tiempo Arduino
t283_abs = cruce_interp(t_resp_smith, y_resp_smith_suave, y283, Dy_smith);
t632_abs = cruce_interp(t_resp_smith, y_resp_smith_suave, y632, Dy_smith);

% Tiempos relativos al instante real del escalón
t1_smith = t283_abs - t_step_smith;
t2_smith = t632_abs - t_step_smith;

% Parámetros Smith
tau_smith = 1.5*(t2_smith - t1_smith);
theta_smith = t2_smith - tau_smith;

if theta_smith < 0
    warning('Theta de Smith salió negativo. Se ajusta a cero.');
    theta_smith = 0;
end

planta_Smith = K_smith/(tau_smith*s + 1);
planta_Smith.InputDelay = theta_smith;

%% =========================================================
%  SIMULACIÓN DE MODELOS
% =========================================================
[y_sim_ID_var, ~]     = lsim(planta_ID, u_dev, t);
[y_sim_LS_var, ~]     = lsim(planta_LS, u_dev, t);
[y_sim_Alf_var, ~]    = lsim(planta_Alfaro, u_dev, t);
[y_sim_Smith_var, ~]  = lsim(planta_Smith, u_dev, t);

y_sim_ID    = y_sim_ID_var + y_0;
y_sim_LS    = y_sim_LS_var + y_0;
y_sim_Alf   = y_sim_Alf_var + y_0;
y_sim_Smith = y_sim_Smith_var + y_0;

%% =========================================================
%  ÍNDICES IAE, ISE Y FIT GLOBAL
% =========================================================
error_ID    = y_real - y_sim_ID;
error_LS    = y_real - y_sim_LS;
error_Alf   = y_real - y_sim_Alf;
error_Smith = y_real - y_sim_Smith;

IAE_ID    = sum(abs(error_ID))*Ts;
IAE_LS    = sum(abs(error_LS))*Ts;
IAE_Alf   = sum(abs(error_Alf))*Ts;
IAE_Smith = sum(abs(error_Smith))*Ts;

ISE_ID    = sum(error_ID.^2)*Ts;
ISE_LS    = sum(error_LS.^2)*Ts;
ISE_Alf   = sum(error_Alf.^2)*Ts;
ISE_Smith = sum(error_Smith.^2)*Ts;

fit_ID    = calcula_fit(y_real, y_sim_ID);
fit_LS    = calcula_fit(y_real, y_sim_LS);
fit_Alf   = calcula_fit(y_real, y_sim_Alf);
fit_Smith = calcula_fit(y_real, y_sim_Smith);

% Fit en la ventana del primer escalón
idx_win = t >= t_step_alf & t <= t_fin_tramo_alf;

fit_ID_win    = calcula_fit(y_real(idx_win), y_sim_ID(idx_win));
fit_LS_win    = calcula_fit(y_real(idx_win), y_sim_LS(idx_win));
fit_Alf_win   = calcula_fit(y_real(idx_win), y_sim_Alf(idx_win));
fit_Smith_win = calcula_fit(y_real(idx_win), y_sim_Smith(idx_win));

IAE_ID_win = sum(abs(error_ID(idx_win)))*Ts;
ISE_ID_win = sum(error_ID(idx_win).^2)*Ts;

IAE_LS_win = sum(abs(error_LS(idx_win)))*Ts;
ISE_LS_win = sum(error_LS(idx_win).^2)*Ts;

IAE_Alf_win = sum(abs(error_Alf(idx_win)))*Ts;
ISE_Alf_win = sum(error_Alf(idx_win).^2)*Ts;

IAE_Smith_win = sum(abs(error_Smith(idx_win)))*Ts;
ISE_Smith_win = sum(error_Smith(idx_win).^2)*Ts;

%% =========================================================
%  MOSTRAR RESULTADOS
% =========================================================
fprintf('\n=============================================================\n');
fprintf('RESULTADOS DE IDENTIFICACIÓN\n');
fprintf('=============================================================\n');

fprintf('\n--- MODELO SYSTEM IDENTIFICATION TOOLBOX - SOPDT ---\n');
fprintf('K     = %.5f\n', K_id);
fprintf('T1    = %.5f s\n', T1_id);
fprintf('T2    = %.5f s\n', T2_id);
fprintf('Theta = %.5f s\n', theta_id);
fprintf('Fit global = %.2f %%\n', fit_ID);
fprintf('Fit ventana primer escalón = %.2f %%\n', fit_ID_win);

fprintf('\n--- MODELO MÍNIMOS CUADRADOS ARX(2,2,nk) ---\n');
fprintf('nk    = %d muestras\n', nk_LS);
fprintf('Ts    = %.4f s\n', Ts);
fprintf('a1    = %.6f\n', a1_LS);
fprintf('a2    = %.6f\n', a2_LS);
fprintf('b1    = %.6f\n', b1_LS);
fprintf('b2    = %.6f\n', b2_LS);
fprintf('Polos z:\n');
disp(roots(den_LS));
fprintf('Ceros z:\n');
disp(zero(planta_LS));
fprintf('Fit global LS  = %.2f %%\n', fit_LS);
fprintf('Fit ventana LS = %.2f %%\n', fit_LS_win);
fprintf('IAE global LS  = %.4f\n', IAE_LS);
fprintf('ISE global LS  = %.4f\n', ISE_LS);

fprintf('\n--- MODELO ALFARO 123C CORREGIDO ---\n');
fprintf('t_step Arduino = %.4f s\n', t_step_alf);
fprintf('t_fin tramo    = %.4f s\n', t_fin_tramo_alf);
fprintf('y0    = %.4f °C\n', y0_alf);
fprintf('yf    = %.4f °C\n', yf_alf);
fprintf('u0    = %.4f %%\n', u0_alf);
fprintf('uf    = %.4f %%\n', uf_alf);
fprintf('Dy    = %.4f °C\n', Dy);
fprintf('Du    = %.4f %%\n', Du);
fprintf('t25 absoluto Arduino = %.4f s\n', t25_abs);
fprintf('t75 absoluto Arduino = %.4f s\n', t75_abs);
fprintf('t1 relativo Alfaro   = %.4f s\n', t1);
fprintf('t2 relativo Alfaro   = %.4f s\n', t2);
fprintf('K     = %.5f\n', K_alf);
fprintf('Tau   = %.5f s\n', tau_alf);
fprintf('Theta = %.5f s\n', theta_alf);
fprintf('Fit global Alfaro  = %.2f %%\n', fit_Alf);
fprintf('Fit ventana Alfaro = %.2f %%\n', fit_Alf_win);

fprintf('\n--- MODELO SMITH CORREGIDO ---\n');
fprintf('t_step Arduino = %.4f s\n', t_step_smith);
fprintf('t_fin tramo    = %.4f s\n', t_fin_tramo_smith);
fprintf('y0    = %.4f °C\n', y0_smith);
fprintf('yf    = %.4f °C\n', yf_smith);
fprintf('u0    = %.4f %%\n', u0_smith);
fprintf('uf    = %.4f %%\n', uf_smith);
fprintf('Dy    = %.4f °C\n', Dy_smith);
fprintf('Du    = %.4f %%\n', Du_smith);
fprintf('t28.3 absoluto Arduino = %.4f s\n', t283_abs);
fprintf('t63.2 absoluto Arduino = %.4f s\n', t632_abs);
fprintf('t1 relativo Smith      = %.4f s\n', t1_smith);
fprintf('t2 relativo Smith      = %.4f s\n', t2_smith);
fprintf('K     = %.5f\n', K_smith);
fprintf('Tau   = %.5f s\n', tau_smith);
fprintf('Theta = %.5f s\n', theta_smith);
fprintf('Fit global Smith  = %.2f %%\n', fit_Smith);
fprintf('Fit ventana Smith = %.2f %%\n', fit_Smith_win);

fprintf('\n--- COMPARATIVA DE ÍNDICES GLOBALES ---\n');
fprintf('Modelo              |     IAE     |     ISE     |   Fit %%\n');
fprintf('-------------------------------------------------------------\n');
fprintf('System ID SOPDT     |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_ID, ISE_ID, fit_ID);
fprintf('Mínimos Cuadrados   |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_LS, ISE_LS, fit_LS);
fprintf('Alfaro 123C         |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_Alf, ISE_Alf, fit_Alf);
fprintf('Smith               |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_Smith, ISE_Smith, fit_Smith);

fprintf('\n--- ÍNDICES EN VENTANA DEL PRIMER ESCALÓN ---\n');
fprintf('System ID SOPDT     | IAE = %8.2f | ISE = %8.2f | Fit = %6.2f %%\n', IAE_ID_win, ISE_ID_win, fit_ID_win);
fprintf('Mínimos Cuadrados   | IAE = %8.2f | ISE = %8.2f | Fit = %6.2f %%\n', IAE_LS_win, ISE_LS_win, fit_LS_win);
fprintf('Alfaro 123C         | IAE = %8.2f | ISE = %8.2f | Fit = %6.2f %%\n', IAE_Alf_win, ISE_Alf_win, fit_Alf_win);
fprintf('Smith               | IAE = %8.2f | ISE = %8.2f | Fit = %6.2f %%\n', IAE_Smith_win, ISE_Smith_win, fit_Smith_win);

%% =========================================================
%  GRÁFICA GLOBAL
% =========================================================
figure('Name', 'Comparativa de Modelos', 'Color', 'w', 'Position', [100 100 850 650]);

subplot(2,1,1);
plot(t, y_real, 'k', 'LineWidth', 2); hold on;
plot(t, y_sim_ID, 'b--', 'LineWidth', 1.5);
plot(t, y_sim_LS, 'r-.', 'LineWidth', 1.5);
plot(t, y_sim_Alf, 'g:', 'LineWidth', 2);
plot(t, y_sim_Smith, 'c-', 'LineWidth', 1.5);

title('Comparativa: Datos reales vs modelos');
ylabel('Temperatura T_1 [°C]');
legend('Real', ...
       sprintf('System ID SOPDT %.2f%%', fit_ID), ...
       sprintf('Mínimos Cuadrados %.2f%%', fit_LS), ...
       sprintf('Alfaro 123C %.2f%%', fit_Alf), ...
       sprintf('Smith %.2f%%', fit_Smith), ...
       'Location', 'best');
grid on;

subplot(2,1,2);
stairs(t, u, 'm', 'LineWidth', 1.5);
xlabel('Tiempo [s]');
ylabel('Potencia H_1 [%]');
legend('Señal de control u(t)', 'Location', 'best');
grid on;

%% =========================================================
%  GRÁFICA DEL PRIMER ESCALÓN CON PUNTOS CARACTERÍSTICOS
% =========================================================
figure('Name', 'Primer escalón - modelos', 'Color', 'w', 'Position', [150 150 900 500]);

plot(t(idx_win), y_real(idx_win), 'k', 'LineWidth', 2); hold on;
plot(t(idx_win), y_sim_ID(idx_win), 'b--', 'LineWidth', 1.8);
plot(t(idx_win), y_sim_Alf(idx_win), 'g--', 'LineWidth', 2);
plot(t(idx_win), y_sim_Smith(idx_win), 'c-.', 'LineWidth', 2);

xline(t_step_alf, 'r--', 'Inicio escalón');
xline(t25_abs, 'g:', 't_{25}');
xline(t75_abs, 'g:', 't_{75}');
xline(t283_abs, 'c:', 't_{28.3}');
xline(t632_abs, 'c:', 't_{63.2}');

plot(t25_abs, y25, 'go', 'MarkerFaceColor', 'g');
plot(t75_abs, y75, 'go', 'MarkerFaceColor', 'g');
plot(t283_abs, y283, 'co', 'MarkerFaceColor', 'c');
plot(t632_abs, y632, 'co', 'MarkerFaceColor', 'c');

title('Primer escalón: modelos');
xlabel('Tiempo Arduino [s]');
ylabel('Temperatura T_1 [°C]');
legend('Real', ...
       sprintf('System ID SOPDT %.2f%% ventana', fit_ID_win), ...
       sprintf('Alfaro 123C %.2f%% ventana', fit_Alf_win), ...
       sprintf('Smith %.2f%% ventana', fit_Smith_win), ...
       'Inicio escalón', ...
       'Location', 'best');
grid on;

%% =========================================================
%  GRÁFICA DE ZONAS USADAS PARA CALCULAR GANANCIA
% =========================================================
figure('Name', 'Zonas usadas para calcular la ganancia', 'Color', 'w', 'Position', [200 200 900 500]);

subplot(2,1,1);
stairs(t_alf, u_alf, 'm', 'LineWidth', 1.5); hold on;
xline(t_step_alf, 'r--', 'Inicio escalón');
xline(t_fin_tramo_alf, 'k--', 'Fin tramo');
xlabel('Tiempo Arduino [s]');
ylabel('H_1 [%]');
title('Entrada H_1 usada para detectar el primer escalón');
grid on;

subplot(2,1,2);
plot(t_alf, y_alf, 'k', 'LineWidth', 1.5); hold on;
plot(t_alf(idx_ini_alf), y_alf(idx_ini_alf), 'bo', 'MarkerSize', 5);
plot(t_alf(idx_fin_alf), y_alf(idx_fin_alf), 'ro', 'MarkerSize', 5);
xline(t_step_alf, 'r--', 'Inicio escalón');
xline(t_fin_tramo_alf, 'k--', 'Fin tramo');
xlabel('Tiempo Arduino [s]');
ylabel('T_1 [°C]');
legend('T_1 real', 'Zona inicial', 'Zona final', 'Location', 'best');
title('Zonas usadas para calcular K');
grid on;

%% =========================================================
%  GRÁFICA DEL MODELO DISCRETO POR MÍNIMOS CUADRADOS
% =========================================================
figure('Name', 'Mínimos Cuadrados ARX(2,2,nk)', 'Color', 'w', 'Position', [250 250 900 500]);

plot(t, y_real, 'k', 'LineWidth', 2); hold on;
plot(t, y_sim_LS, 'r--', 'LineWidth', 1.8);
xline(t_step_LS, 'b--', 'Inicio escalón usado');
xlabel('Tiempo Arduino [s]');
ylabel('Temperatura T_1 [°C]');
title(sprintf('Modelo discreto por mínimos cuadrados ARX(2,2,%d)', nk_LS));
legend('Real', sprintf('ARX LS %.2f%%', fit_LS), 'Inicio escalón', 'Location', 'best');
grid on;

%% =========================================================
%  FUNCIONES LOCALES
%  No poner código normal debajo de estas funciones.
% =========================================================

function idx_steps = detectar_escalones(uvec)

    uvec = uvec(:);
    du = abs(diff(uvec));

    if isempty(du)
        error('No hay suficientes datos para detectar escalones.');
    end

    max_du = max(du);

    if max_du < 1e-9
        error('No se detectó ningún cambio en la señal de entrada.');
    end

    umbral = max(0.05*max_du, 0.5);

    candidatos = find(du >= umbral) + 1;

    if isempty(candidatos)
        [~, idxmax] = max(du);
        candidatos = idxmax + 1;
    end

    min_sep = 5;
    idx_steps = candidatos(1);

    for k = 2:length(candidatos)
        if candidatos(k) - idx_steps(end) > min_sep
            idx_steps(end+1,1) = candidatos(k); %#ok<AGROW>
        end
    end
end

function [Theta, yhat, yval, Phi] = estima_arx22(y, u, nk)

    y = y(:);
    u = u(:);

    N = length(y);

    k_min = max(3, nk + 2);

    if N <= k_min
        error('La ventana de identificación es muy corta para el retardo nk seleccionado.');
    end

    Y = y(k_min:N);
    Phi = zeros(length(Y), 4);

    fila = 1;

    for k = k_min:N
        Phi(fila,:) = [ ...
            y(k-1), ...
            y(k-2), ...
            u(k-nk), ...
            u(k-nk-1) ...
        ];

        fila = fila + 1;
    end

    Theta = Phi\Y;

    yhat = Phi*Theta;
    yval = Y;
end

function tc = cruce_interp(tvec, yvec, yobj, Dy)

    tvec = tvec(:);
    yvec = yvec(:);

    if Dy >= 0
        idx = find(yvec(1:end-1) <= yobj & yvec(2:end) >= yobj, 1, 'first');
    else
        idx = find(yvec(1:end-1) >= yobj & yvec(2:end) <= yobj, 1, 'first');
    end

    if isempty(idx)
        error('No se encontró el cruce solicitado. Revise la ventana del primer escalón o el valor final usado.');
    end

    t1_loc = tvec(idx);
    t2_loc = tvec(idx+1);
    y1_loc = yvec(idx);
    y2_loc = yvec(idx+1);

    if abs(y2_loc - y1_loc) < 1e-12
        tc = t1_loc;
    else
        tc = t1_loc + (yobj - y1_loc)*(t2_loc - t1_loc)/(y2_loc - y1_loc);
    end
end

function fit = calcula_fit(yreal, ymodelo)

    yreal = yreal(:);
    ymodelo = ymodelo(:);

    den = norm(yreal - mean(yreal));

    if den < 1e-12
        fit = NaN;
    else
        fit = 100*(1 - norm(yreal - ymodelo)/den);
    end
end

function m = promedio_robusto(x)

    x = x(:);

    if isempty(x)
        error('No hay datos para calcular el promedio.');
    end

    med = median(x);
    mad_val = median(abs(x - med));

    if mad_val < 1e-12
        m = mean(x);
        return
    end

    sigma_aprox = 1.4826*mad_val;
    idx_ok = abs(x - med) <= 3*sigma_aprox;

    if sum(idx_ok) < max(3, round(0.5*length(x)))
        m = mean(x);
    else
        m = mean(x(idx_ok));
    end
end