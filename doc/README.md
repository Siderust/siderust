# Siderust manual

Siderust provides typed coordinates, time conversions, ephemerides, and
observation geometry for astronomy and satellite mechanics. This manual explains
how to run a calculation, choose the physical models and data it needs, and
interpret the result.

- **Upgrade.** [Migrate from Siderust 0.19](guides/migrating-from-0.19.md)
  and [migrate Rust code to affn 0.13](guides/affn-013-migration.md).
- **Start here.** [Compute the Earth–Mars separation](getting-started/quickstart.md)
  with the default build and a fixed epoch.
- **Do a calculation.** [Transform coordinates](guides/coordinate-transformations.md),
  [choose an ephemeris](guides/ephemeris-backends.md),
  [cross-match stellar catalogs](guides/stellar-cross-matching.md),
  [predict satellite visibility](guides/satellite-visibility.md), or
  [observe from a lunar site](guides/lunar-observations.md), or
  [compare geometric and apparent observations](guides/apparent-observations.md),
  or [point a spacecraft at a target](guides/target-pointing.md),
  or [propagate a DSST trajectory](guides/dsst-propagation.md),
  or [propagate a maneuver schedule](guides/maneuver-propagation.md),
  or [evaluate attitude environment loads](guides/attitude-environment.md),
  or [propagate attitude and coupled spacecraft trajectories](guides/attitude-propagation.md).
  For specialized deployments, see [compact offline builds](guides/embedded.md)
  and [lunar geometry with SPICE kernels](guides/spice-kernels.md).
- **Understand the result.** Read about [coordinates and reference frames](concepts/coordinates-and-frames.md),
  [time and Earth orientation](concepts/time-and-earth-orientation.md), and
  [model accuracy and reproducibility](concepts/accuracy-and-models.md).
- **Look up a contract.** See the [portability matrix](reference/portability.md), [features and data](reference/features-and-data.md),
  [coordinate and evaluation guarantees](reference/guarantees.md),
  [API stability policy](reference/stability.md), and
  [Rust API documentation](https://docs.rs/siderust).
- **Contribute.** Start with the [crate boundaries and transform invariants](contributing/architecture.md)
  and the [documentation maintenance guide](contributing/documentation.md).

The [example gallery](../examples/README.md) covers event searches, target
tracking, orbit propagation, and other workflows. The [C ABI documentation](../siderust-ffi/README.md)
describes the bindings shipped in this checkout.
