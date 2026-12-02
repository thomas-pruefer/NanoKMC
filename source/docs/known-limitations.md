# Supported models and limits

| Case capability | Supported domain | Example or check |
|---|---|---|
| Exchange graph | Regular periodic FCC, SC, primitive BCC or a custom Bravais graph of forward integer translations and their reverses. Wrapped edges must form a valid simple regular graph. | [BCC vacancy exchange](../examples/case_bcc_vacancy/case.toml), [SC local law](../examples/case_sc_delta_h/case.toml), [FCC phase separation](../examples/case_fcc/case.toml) |
| Composition and eligibility | One label per site. Generic supports 2–16 distinct species. BinaryNN requires two. Unordered allowed unlike pairs form a symmetric structural mask. Exchange conserves each label count. | A 20% A binary **filled lattice** has 80% B. To represent a vacancy, include its label and specify its exchanges. The BCC example has ten V labels. |
| Physical interactions | Finite symmetric exchange-edge pair energies, additional energy shells, site energies and per-edge overrides. A supported local mobility factor in [0,1] can multiply the Metropolis acceptance. | [Energy shells and local file formats](regular-local-exchange.md) |
| Supplied local laws | Finite signed final-minus-initial energy changes at positive thermal energy, or complete probabilities in [0,1] with a temperature declaration. Layouts restrict the applicable geometry and species count. | [FCC layouts and regular stencils](case-interface.md#energy-and-probability), [SC probability example](../examples/case_sc_probability/case.toml) |
| Newman–Barkema clocks | Mean attempted-trial MCS or exact discrete-attempt MCS. With degree `z` and `B` eligible undirected edges, each selected proposal credits `z/(2B)` mean MCS. The exact clock counts `N` original opportunities per MCS. | [Clock and pending waits](exact-attempt-clock.md) |
| Comparison methods | Classical, Partial Filter, Rate Category and Exact Class use their original binary power-of-two FCC, unrestricted like-bond benchmark law and method-specific mean clock. | [Methods and denominators](solvers.md) |
| Batch outputs | Read-only scalar observation, occupation frames, exact-clock Newman–Barkema checkpoint, optional particle IDs and accepted exchanges. Legacy morphology and visualization operate on their supported native input. | [Output and restart schedules](case-interface.md#independent-outputs-and-tracking), [legacy exports](output-features.md) |
| Editable session | Exact-clock Newman–Barkema at time zero on a supported case. A validated edit updates the existing sites and can change populations. Particle IDs, batch checkpoint publication and profiling require the corresponding batch facilities. | [CaseSession](case-interface.md#coupling-a-controller) |
| Profiling | Summary work counts and segment times in a profiler-capable build. Detailed semantic-phase sampling requires supported Windows facilities and a second permitted physical core. | [Modes, phase boundaries and measured costs](profiling.md) |

## Scientific interpretation

A zero entry in a probability table rejects a selected exchange. An absent species pair in the structural mask prevents selection and changes the eligible population used by the filtered clock. Eligibility that depends on remote neighbours would require a new rule for updating the affected bonds. Physical exchange on an irregular, changing or open graph and reactions that create sites require additional model support. A probability table alone establishes neither detailed balance nor a conversion from MCS to seconds. The SC, BCC and vacancy examples demonstrate their specified local dynamics. Material-specific solubilities and tracer correlation factors require separate scientific validation.

## Software boundaries

The private binary distribution targets Windows x86-64. Its runtime and workflows are qualified on the Windows host recorded in the review. The platform matrix identifies the independent Linux GCC ordinary-build result and the targets still awaiting compilation or qualification. Detailed sampling requires the supported Windows facilities and two permitted physical cores. [Platform matrix](platform-support.md) · [Installation and dependencies](quickstart.md)

The supported public paths are the installed executable and its matching Python case helpers. Existing native run folders remain readable through `nanokmc DIRECTORY`. No stable C++ library ABI is installed. Large systems are constrained by memory and native indices. Packed legacy FCC inputs additionally have half-grid exponent constraints.

For same-trajectory continuation, keep the compatible exact-clock model and its complete restart files. A frame or packed mean-clock occupation can initialize a new run from the configured seed. Record both the public model and the worker identity with each result. [Restart products](native-observations.md) · [Precedents and scope](literature.md)
