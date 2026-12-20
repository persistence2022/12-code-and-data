function c=ring_parameters
c.nbolt=8;c.bolt_stiffness=1;c.contact_stiffness=1;c.preload=10;c.edge_mean=1;
c.contrasts=[0 .2 .4 .6 .8 .95];c.orientations_deg=0:15:165;c.load_phases_deg=0:30:330;
c.intervals_per_period=[256 512 1024];c.periods=4;c.exponents=[3 5];
c.axial_amplitude=.8;c.Mx_over_R_amplitude=6;c.My_over_R_amplitude=2;
c.My_phase_offset=.4;c.second_harmonic=.15;c.nearcritical_fraction=.02;c.force_scale=1;
c.tolerances=struct('equilibrium',1e-11,'axial_identity',1e-12,'closed_contact_margin',0,'refinement_demand',.01);
end
