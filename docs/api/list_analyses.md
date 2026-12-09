# `list_analyses`

**List the analyses** · access `read`: reads the project or the results

The analyses of results (polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps), which solved physics each applies to and, per physics, whether its result is `stale`.

## Arguments

None.

Lengths are in metres and every unit is SI unless the argument says otherwise.

## Example

A line of a command list (`nyx check`, `nyx run`), made from the schema with placeholder values (`<...>` is text to replace):

```json
{"cmd":"list_analyses","args":{}}
```
