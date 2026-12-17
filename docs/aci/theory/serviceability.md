# Elastic stiffness and deflection

Use ACI 318-19 §24.2 for the implemented nonprestressed one-way workflow. The [API](../../api/codes/aci318_19/serviceability.md) uses mm, N and MPa. Obtain service loads separately. A nominal strength block cannot supply elastic service stiffness.

## Section model

Use the [section method](../../api/sections/aci.md) with an explicit service modulus from §19.2.2 or a justified project value. A section made from material geometry still needs this input. Use the appropriate lightweight factor for rupture. Top compression represents positive bending in the worked example. For negative bending recompute with bottom compression and the applicable reinforcement. The solver fixes the neutral axis parallel to x and imposes zero axial force. Arbitrary unsymmetric bending may require a coupled solution.

* Ig is the centroidal second moment of the concrete polygon, excluding holes and ignoring reinforcement.
* Itr uses the full concrete polygon and adds (n − 1)As at each bar with n = Es/Ec. Its centroid differs from the gross centroid.
* Icr uses only compressed concrete. Each steel point contributes nAs in tension and (n − 1)As in compression. The first moment vanishes about the cracked axis. Bar self-inertia is neglected.

Equation (24.2.3.5) gives Mcr = fr Ig / yt using the gross centroid and extreme tension fibre. Use Ig through a service moment magnitude of 2Mcr/3. Above that threshold take r = 2Mcr/(3|Ma|) and Ie = Icr / [1 − r²(1 − Icr/Ig)]. The functions reject Icr above Ig for this approximation. Check heavily reinforced sections separately.

## Member response

For a prismatic simple span use midspan properties. For a cantilever use the support. Sections 24.2.3.6 and 24.2.3.7 also permit critical-section averaging or midspan properties for applicable continuous members. Do not average moments before evaluating stiffness.

For uniform loading the elastic peak equals C w L⁴/(Ec Ie). The coefficients for simple, fixed-fixed and cantilever members are 5/384, 1/384 and 1/8. For a propped cantilever the displacement coefficient at distance tL from the fixed end is t²(1 − t)(3 − 2t)/48. Its maximum occurs at t = (15 − √33)/16. Use a consistent constant stiffness. These idealizations do not solve arbitrary frame restraint, variable stiffness, two-way action or prestress.

## Time and acceptance

Equation (24.2.4.1.1) multiplies the immediate sustained response by ξ/(1 + 50ρ′) for additional deflection. Use the compression steel ratio at midspan or at a cantilever support. The duration lookup accepts the tabulated months only, including durations of at least five years. For other durations document the selected ξ separately.

The [example](../examples/slabs/deflection.md) distinguishes immediate live movement, total movement and movement following attachment. Use the same location and direction throughout. Check the appropriate Table 24.2.2 case. Immediate floor live loading uses L/360. For flat roofs consider the governing roof live, snow or rain response against L/180. These immediate limits apply where damage-sensitive elements are absent. Check movement after attachment against L/480 for sensitive elements or L/240 for tolerant elements. Check actual tolerances, any damage prevention provisions, ponding and structural interactions separately.

## Verification and reading

The section regressions compare translated and reflected rectangles, compression steel, holes and disconnected compression regions against analytical solutions. The member regressions exercise the cracking boundary, support coefficients, duration, attachment and limit selection.

* [Scanlon and Bischoff on restraint and prior loading](https://www.concrete.org/publications/internationalconcreteabstractsportal.aspx?id=19864&m=details) motivates the prior-load sensitivity check for lightly reinforced members.
* [Bischoff on the effective inertia model](https://www.concrete.org/publications/internationalconcreteabstractsportal.aspx?i=51745652&m=details) explains the basis for the change. [StructurePoint’s revision review](https://www.structurepoint.org/pdfs/StructurePoint_Software_Impact_of_changes_from_ACI_318-14_to_ACI-318-19.pdf#page=8) compares the 2014 and 2019 procedures.
* [ACI Committee 435’s report](https://www.concrete.org/store/productdetail.aspx?ItemID=43520&Language=English&Units=US_Units) lists examples A.1 and A.3 for a simple slab and continuous beam. [Bischoff’s continuous slab example](https://www.concrete.org/publications/internationalconcreteabstractsportal.aspx?ID=51746784&m=details) is a further benchmark candidate. These published examples have not been reproduced here.

See [edition differences](../edition-differences.md) before applying a limit to a cantilever.
