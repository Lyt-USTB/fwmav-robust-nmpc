function f = frequencyFromNormalizedCommand(c,model)
%FREQUENCYFROMNORMALIZEDCOMMAND Flapping frequency for a normalized command.

cmd = model.bench.motorCommand;
raw = cmd(1)+c*(cmd(end)-cmd(1));
f = interp1(cmd,model.bench.frequency_Hz,raw,'pchip');
end
