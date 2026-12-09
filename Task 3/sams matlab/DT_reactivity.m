function OV = DT_reactivity(T_keV)
% <ov>: DT fusion reactivity <sigma * v> in m^3/s (from D.5)
% T_keV: Temperature in keV

k = [-60.4593, 6.1371, -0.8609, 0.0356, -0.0045];

O = 0;

for i = 1:5

O = O + k(i)*log(T_keV).^(i-1);

end

OV = exp(O);

end
