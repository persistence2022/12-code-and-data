function [q,t] = ring_load_history(c,phase,ns)
t=linspace(0,2*pi*c.periods,ns*c.periods+1);
p=deg2rad(phase);
q=[c.axial_amplitude*sin(t);...
   c.Mx_over_R_amplitude*(cos(t)+c.second_harmonic*cos(2*t+.3));...
   c.My_over_R_amplitude*(sin(t+p+c.My_phase_offset)+c.second_harmonic*sin(3*t+.7))];
end
