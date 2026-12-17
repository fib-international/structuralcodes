# One-way slab deflection and prior cracking

Prior cracking changes the outcome of this synthetic floor check. The calculated movement after attachment increases from 7.73 to 10.22 mm against a 10.00 mm limit. Establish the loading sequence before accepting a result near the limit.

## Assumptions

A simply supported 1000 mm strip spans 4800 mm. The slab is 250 mm thick with six 200 mm² bars at an effective depth of 205 mm. Assume normalweight concrete with specified strength 30 MPa, service modulus 25,000 MPa and steel modulus 200,000 MPa. The dead, sustained and full service line loads are cumulative and include self-weight. All sustained loading precedes attachment. Assume five years of sustained loading, no compression steel and no deduction for prior creep.

~~~python
from math import isclose
from shapely.geometry import box
from structuralcodes.codes import aci318_19 as aci
from structuralcodes.sections import ACISection

span = 4800
bars = [(x, 45, 200) for x in range(100, 1000, 160)]
section = ACISection(box(0, 0, 1000, 250), bars, fc=30, fy=420)
p = section.service_properties(Ec=25_000)

def scenario(prior_load):
    def response(w):
        # Use peak moment for stiffness and actual line load for deflection.
        ma = max(w, prior_load) * span**2 / 8
        ie = aci.effective_inertia(p.Ig, p.Icr, p.Mcr, ma)
        return aci.uniform_deflection(w, span, p.Ec, ie, support="simple")

    return aci.deflection_history(
        dead=response(6), sustained=response(7), full=response(11),
        rho_prime=0, xi=aci.sustained_factor(60),
    )

initial = scenario(0)
prior = scenario(11)
limit = aci.deflection_limit(span, "sensitive")
assert isclose(initial.after_attachment, 7.733607, abs_tol=1e-6)
assert isclose(prior.after_attachment, 10.222774, abs_tol=1e-6)
assert initial.after_attachment < limit < prior.after_attachment
~~~

## Independent calculation

For this rectangle, n = 8 and the neutral axis depth c solves 1000 c²/2 = 9600 (205 − c). This gives c = 53.87 mm, Icr = 271.38 million mm⁴ and Ig = 1302.08 million mm⁴. The cracking moment is 35.53 kN m. Two thirds of that moment is 23.69 kN m. The sustained moment of 20.16 kN m is below the threshold. The full moment of 31.68 kN m reduces Ie to 486.82 million mm⁴.

The two assumptions give different sustained responses under the same 7 N/mm. Multiplying that response by two gives additional time-dependent movement. Add the immediate change between sustained and full load once.

| Stiffness basis | Immediate sustained (mm) | Immediate full (mm) | Additional (mm) | After attachment (mm) |
| --- | ---: | ---: | ---: | ---: |
| Moment at each stage | 1.49 | 6.25 | 2.97 | 7.73 |
| Prior full-load stiffness retained | 3.98 | 6.25 | 7.95 | 10.22 |

The second row is a sensitivity check for a previously loaded member. It assumes no stiffness recovery and does not simulate residual deformation. The comparison uses the sensitive attachment row of Table 24.2.2. See the [engineering basis](../../theory/serviceability.md) for other cases.
