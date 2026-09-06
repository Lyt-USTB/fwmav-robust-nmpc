function wind_G = wind_velocity_global(t,nonideal)
%WIND_VELOCITY_GLOBAL Periodic airflow and an interval gust.

wind_G = zeros(3,1);
if isfield(nonideal,'periodic_airflow') && nonideal.periodic_airflow
    A = nonideal.periodic_airflow_amplitude_mps;
    frequency = nonideal.periodic_airflow_frequency_Hz;
    wind_G = wind_G+A*[sin(2*pi*frequency*t); ...
        cos(2*pi*frequency*t);0];
end
if isfield(nonideal,'step_gust') && nonideal.step_gust ...
        && t>=nonideal.gust_start_s && t<=nonideal.gust_end_s
    wind_G = wind_G+nonideal.gust_velocity_G_mps(:);
end
end
