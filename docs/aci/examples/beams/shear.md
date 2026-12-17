# Beam minimum shear reinforcement

An ordinary nonprestressed beam can require minimum transverse steel even when Vu is below φVc. Assume normalweight 4000 psi concrete, 12 in. web width, 20 in. effective depth, longitudinal ratio 0.01 and zero axial load. No Table 9.6.3.1 exception applies.

~~~python
from structuralcodes.codes import aci318_19 as aci

fc = 4000 * aci.PSI_TO_MPA
bw, d = 12 * aci.IN_TO_MM, 20 * aci.IN_TO_MM
vu = 12 * aci.KIP_TO_N
vc = aci.Vc_detailed(fc, bw, d, rho_w=0.01)
assert aci.beam_min_shear_required(vu, fc, bw, d)
assert not aci.exceeds_concrete_shear_strength(vu, aci.phi_shear() * vc)
~~~

With φ = 0.75 the §9.6.3.1 trigger is 0.75√4000 × 12 × 20 = 11.38 kip. Table 22.5.5.1(c) gives φVc of about 16.02 kip. The 12 kip demand exceeds the first value. Size and detail the minimum reinforcement before relying on a reinforced shear branch.
