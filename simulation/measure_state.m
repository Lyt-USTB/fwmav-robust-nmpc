function measured = measure_state(x,nonideal,stream)
%MEASURE_STATE Apply the specified Gaussian sensor noise when enabled.

if nargin<3 || isempty(stream)
    stream = RandStream.getGlobalStream;
end
measured = x(1:12);
if isfield(nonideal,'sensor_noise') && nonideal.sensor_noise
    measured = measured+nonideal.sensor_sigma(:).*randn(stream,12,1);
end
end
