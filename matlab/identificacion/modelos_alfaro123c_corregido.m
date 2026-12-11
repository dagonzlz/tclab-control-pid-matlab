clc
clear
close all

% Datos
% El CSV debe estar en la misma carpeta que este script.
datos = readtable('tclab_dyn_data1_75_25_55.csv');
t = datos.Time;
u = datos.H1;
y_real = datos.T1;

Ts = mean(diff(t));
u_0 = u(1);
y_0 = y_real(1);

u_dev = u - u_0;
y_dev = y_real - y_0;

s = tf('s');

%% Modelo Identification Toolbox
K_id = 0.58508;
tau_id = 25.821;
theta_id = 3.553;

planta_ID = K_id / (tau_id*s + 1);
planta_ID.InputDelay = theta_id;

%% Modelo por mínimos cuadrados
N = length(y_dev);
d = 4; % retardo en muestras

Y_ls   = y_dev(d+2:N);
y_prev = y_dev(d+1:N-1);
u_prev = u_dev(1:N-d-1);

Phi = [y_prev, u_prev];
Theta = Phi \ Y_ls;

a1 = Theta(1);
b1 = Theta(2);

tau_ls = -Ts / log(a1);
K_ls = b1 / (1 - a1);

planta_LS = K_ls / (tau_ls*s + 1);
planta_LS.InputDelay = d*Ts;

%% Modelo por Alfaro 123C corregido
% Correcciones aplicadas:
% 1) Alfaro 123C usa tres puntos de la curva: t25, t50 y t75.
% 2) Los tiempos t25, t50 y t75 se miden desde el instante real del escalón,
%    no desde t = 0 del archivo.
% 3) Se usa interpolación lineal para evitar error por tomar el punto más cercano.
% 4) El modelo resultante es de segundo orden más tiempo muerto:
%    P(s)=K*exp(-L*s)/((T1*s+1)*(T2*s+1)).

% Ventana del primer escalón. Ajuste si su primer escalón dura distinto.
idx_alf = t >= 0 & t <= 200;

t_alf = t(idx_alf);
u_alf = u(idx_alf);
y_alf = y_real(idx_alf);

% Detectar el instante real del escalón de entrada.
du_alf = abs(diff(u_alf));
[du_max, idx_du_max] = max(du_alf);
idx_step = idx_du_max + 1;
t_step = t_alf(idx_step);

% Valores iniciales y finales del escalón.
idx_base = 1:max(idx_step-1,1);
idx_final = max(length(y_alf)-10,1):length(y_alf);

y0_alf = mean(y_alf(idx_base));
yf_alf = mean(y_alf(idx_final));
u0_alf = mean(u_alf(idx_base));
uf_alf = mean(u_alf(idx_final));

Dy = yf_alf - y0_alf;
Du = uf_alf - u0_alf;
K_alf = Dy / Du;

% Niveles característicos.
y25 = y0_alf + 0.25*Dy;
y50 = y0_alf + 0.50*Dy;
y75 = y0_alf + 0.75*Dy;

% Respuesta después del escalón, con tiempo relativo al escalón.
t_rel = t_alf(idx_step:end) - t_step;
y_rel = y_alf(idx_step:end);
y_filt = movmean(y_rel, 5);

% Cruces interpolados.
t25 = tiempo_cruce_lineal(t_rel, y_filt, y25, Dy);
t50 = tiempo_cruce_lineal(t_rel, y_filt, y50, Dy);
t75 = tiempo_cruce_lineal(t_rel, y_filt, y75, Dy);

% Alfaro 123C, método general.
a_alf = (-0.6240*t25 + 0.9866*t50 - 0.3626*t75) / ...
        ( 0.3533*t25 - 0.7036*t50 + 0.3503*t75);

% Si por ruido el valor de a cae fuera del intervalo físico, se usa el método simplificado.
if ~isfinite(a_alf) || a_alf < 0 || a_alf > 1
    warning('a de Alfaro 123C salió fuera de [0,1]. Se aplica versión simplificada.');
    Lp = 1.5552*t25 - 0.5552*t75;
    Tp = 0.5776*(t75 - t25);
    a_alf = (t50 - Lp - 1.4362*Tp) / (1.9844*Tp - t50 + Lp);
    a_alf = max(min(a_alf,1),0); % solo para evitar parámetros no físicos por ruido
    Tpp = 2*Tp/(1 + a_alf);
    L_alf = Lp;
else
    Tpp = (t75 - t25) / (0.9866 + 0.8036*a_alf);
    L_alf = t75 - (1.3421 + 1.3455*a_alf)*Tpp;
end

T1_alf = Tpp;
T2_alf = a_alf*Tpp;
L_alf = max(L_alf, 0); % tiempo muerto físico no negativo

planta_Alfaro = K_alf / ((T1_alf*s + 1)*(T2_alf*s + 1));
planta_Alfaro.InputDelay = L_alf;

%% Modelo por Smith corregido
% Mismo detalle: t28.3 y t63.2 deben medirse respecto al inicio del escalón.
idx_smith = t >= 0 & t <= 200;

t_smith = t(idx_smith);
u_smith = u(idx_smith);
y_smith = y_real(idx_smith);

du_smith = abs(diff(u_smith));
[~, idx_du_smith] = max(du_smith);
idx_step_smith = idx_du_smith + 1;
t_step_smith = t_smith(idx_step_smith);

idx_base_smith = 1:max(idx_step_smith-1,1);
idx_final_smith = max(length(y_smith)-10,1):length(y_smith);

y0_smith = mean(y_smith(idx_base_smith));
yf_smith = mean(y_smith(idx_final_smith));
u0_smith = mean(u_smith(idx_base_smith));
uf_smith = mean(u_smith(idx_final_smith));

Dy_smith = yf_smith - y0_smith;
Du_smith = uf_smith - u0_smith;
K_smith = Dy_smith / Du_smith;

y283 = y0_smith + 0.283 * Dy_smith;
y632 = y0_smith + 0.632 * Dy_smith;

t_smith_rel = t_smith(idx_step_smith:end) - t_step_smith;
y_smith_rel = y_smith(idx_step_smith:end);
y_smith_filt = movmean(y_smith_rel, 5);

t1_smith = tiempo_cruce_lineal(t_smith_rel, y_smith_filt, y283, Dy_smith);
t2_smith = tiempo_cruce_lineal(t_smith_rel, y_smith_filt, y632, Dy_smith);

tau_smith   = 1.5 * (t2_smith - t1_smith);
theta_smith = max(t2_smith - tau_smith, 0);

planta_Smith = K_smith / (tau_smith*s + 1);
planta_Smith.InputDelay = theta_smith;

%% Simulación de modelos
[y_sim_ID_var, ~]     = lsim(planta_ID, u_dev, t);
[y_sim_LS_var, ~]     = lsim(planta_LS, u_dev, t);
[y_sim_Alf_var, ~]    = lsim(planta_Alfaro, u_dev, t);
[y_sim_Smith_var, ~]  = lsim(planta_Smith, u_dev, t);

y_sim_ID    = y_sim_ID_var + y_0;
y_sim_LS    = y_sim_LS_var + y_0;
y_sim_Alf   = y_sim_Alf_var + y_0;
y_sim_Smith = y_sim_Smith_var + y_0;

%% Índices IAE, ISE y Fit sobre todo el registro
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

var_y = norm(y_real - mean(y_real));

fit_ID    = 100*(1 - norm(error_ID)/var_y);
fit_LS    = 100*(1 - norm(error_LS)/var_y);
fit_Alf   = 100*(1 - norm(error_Alf)/var_y);
fit_Smith = 100*(1 - norm(error_Smith)/var_y);

% Fit adicional solo en la ventana usada para Alfaro. Útil para revisar la curva de reacción.
idx_fit_alf = idx_alf;
var_y_alf = norm(y_real(idx_fit_alf) - mean(y_real(idx_fit_alf)));
fit_Alf_ventana = 100*(1 - norm(error_Alf(idx_fit_alf))/var_y_alf);

%% Mostrar resultados
fprintf('\n--- MODELO IDENTIFICATION TOOLBOX ---\n');
fprintf('K     = %.5f\n', K_id);
fprintf('Tau   = %.5f s\n', tau_id);
fprintf('Theta = %.5f s\n\n', theta_id);

fprintf('--- MODELO MÍNIMOS CUADRADOS ---\n');
fprintf('K     = %.5f\n', K_ls);
fprintf('Tau   = %.5f s\n', tau_ls);
fprintf('Theta = %.5f s\n\n', d*Ts);

fprintf('--- MODELO ALFARO 123C CORREGIDO ---\n');
fprintf('t_step = %.4f s\n', t_step);
fprintf('y0     = %.4f °C\n', y0_alf);
fprintf('yf     = %.4f °C\n', yf_alf);
fprintf('u0     = %.4f %%\n', u0_alf);
fprintf('uf     = %.4f %%\n', uf_alf);
fprintf('t25    = %.4f s desde el escalón\n', t25);
fprintf('t50    = %.4f s desde el escalón\n', t50);
fprintf('t75    = %.4f s desde el escalón\n', t75);
fprintf('K      = %.5f\n', K_alf);
fprintf('a      = %.5f\n', a_alf);
fprintf('T1     = %.5f s\n', T1_alf);
fprintf('T2     = %.5f s\n', T2_alf);
fprintf('L      = %.5f s\n\n', L_alf);

fprintf('--- MODELO SMITH CORREGIDO ---\n');
fprintf('t_step = %.4f s\n', t_step_smith);
fprintf('y0     = %.4f °C\n', y0_smith);
fprintf('yf     = %.4f °C\n', yf_smith);
fprintf('u0     = %.4f %%\n', u0_smith);
fprintf('uf     = %.4f %%\n', uf_smith);
fprintf('t1 (28.3%%) = %.4f s desde el escalón\n', t1_smith);
fprintf('t2 (63.2%%) = %.4f s desde el escalón\n', t2_smith);
fprintf('K      = %.5f\n', K_smith);
fprintf('Tau    = %.5f s\n', tau_smith);
fprintf('Theta  = %.5f s\n\n', theta_smith);

fprintf('--- COMPARATIVA DE ÍNDICES SOBRE TODO EL REGISTRO ---\n');
fprintf('Modelo              |     IAE     |     ISE     |   Fit %%\n');
fprintf('-------------------------------------------------------------\n');
fprintf('System ID           |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_ID, ISE_ID, fit_ID);
fprintf('Mínimos Cuadrados   |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_LS, ISE_LS, fit_LS);
fprintf('Alfaro 123C         |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_Alf, ISE_Alf, fit_Alf);
fprintf('Smith               |  %8.2f   |  %8.2f   |  %6.2f\n', IAE_Smith, ISE_Smith, fit_Smith);
fprintf('\nFit Alfaro 123C en la ventana del primer escalón: %.2f %%\n', fit_Alf_ventana);

%% Gráficas
figure('Name', 'Comparativa de Modelos', 'Color', 'w', 'Position', [100 100 850 650]);

subplot(2,1,1);
plot(t, y_real, 'k', 'LineWidth', 2); hold on;
plot(t, y_sim_ID, 'b--', 'LineWidth', 1.5);
plot(t, y_sim_LS, 'r-.', 'LineWidth', 1.5);
plot(t, y_sim_Alf, 'g:', 'LineWidth', 2);
plot(t, y_sim_Smith, 'c-', 'LineWidth', 1.5);

title('Comparativa: Datos Reales vs Modelos');
ylabel('Temperatura T_1 [°C]');
legend('Real', ...
    sprintf('System ID (Fit: %.2f%%)', fit_ID), ...
    sprintf('Mínimos Cuadrados (Fit: %.2f%%)', fit_LS), ...
    sprintf('Alfaro 123C (Fit: %.2f%%)', fit_Alf), ...
    sprintf('Smith (Fit: %.2f%%)', fit_Smith), ...
    'Location', 'best');
grid on;

subplot(2,1,2);
stairs(t, u, 'm', 'LineWidth', 1.5);
xlabel('Tiempo [s]');
ylabel('Potencia H_1 [%]');
legend('Señal de Control u(t)', 'Location', 'best');
grid on;

%% Función local para interpolar el tiempo de cruce
function tc = tiempo_cruce_lineal(tvec, yvec, nivel, Dy)
    if Dy >= 0
        idx = find(yvec >= nivel, 1, 'first');
    else
        idx = find(yvec <= nivel, 1, 'first');
    end

    if isempty(idx)
        error('No se encontró cruce para el nivel %.4f. Revise la ventana del escalón.', nivel);
    end

    if idx == 1
        tc = tvec(1);
        return
    end

    y1 = yvec(idx-1); y2 = yvec(idx);
    t1 = tvec(idx-1); t2 = tvec(idx);

    if abs(y2 - y1) < eps
        tc = t2;
    else
        tc = t1 + (nivel - y1)*(t2 - t1)/(y2 - y1);
    end
end
