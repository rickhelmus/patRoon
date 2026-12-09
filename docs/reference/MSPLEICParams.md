# Extracted Ion Chromatogram parameters for MS peak lists

Parameters for creation of extracted ion chromatograms (EICs) from
[MSPeakLists](https://rickhelmus.github.io/patRoon/reference/MSPeakLists-class.md).

## Usage

``` r
getDefMSPLEICParams(...)
```

## Arguments

- ...:

  optional named arguments that override defaults.

## Details

These parameters configure the creation of EICs that are generated for
[MSPeakLists](https://rickhelmus.github.io/patRoon/reference/MSPeakLists-class.md),
*e.g.* by the
[`plotChroms`](https://rickhelmus.github.io/patRoon/reference/MSPeakLists-class.md)
method for MSPeakLists,
[`deconvolute`](https://rickhelmus.github.io/patRoon/reference/MSPeakLists-class.md)
method for MSPeakLists and
[`report`](https://rickhelmus.github.io/patRoon/reference/reporting.md).
They should be passed as a named `list` as the `MSPLEICParams` argument
to the respective functions. The `getDefMSPLEICParams` function
generates such parameter list with defaults.

The following parameters exist:

- `maxGap` Bruker TIMS data (and maybe others?) seem to omit zero
  intensity scans, which will lead to time gaps between spectra and
  incorrect EICs. A gap is determined if two MS timepoints differ more
  than `maxGap` seconds. If a gap is detected, then appropriate zero
  intensity points are added to the EIC with an interval based on the
  median MS scan time. Set to `0` to disable this.

- `minIntensityIMS` (**IMS workflow**) Raw intensity threshold for IMS
  data. This is primarily intended to speed up raw data processing.

- `rtWindow` Additional retention time window (seconds) that is
  subtracted from and added to the minimum and maximum retention time of
  the feature, respectively. Set to `Inf` to use the full retention time
  range. Defaults to `defaultLim("retention", "wide")` (see
  [limits](https://rickhelmus.github.io/patRoon/reference/limits.md)).

- `mzWindow` Additional *m/z* window that is subtracted from and added
  to the *m/z* of the feature, respectively. Defaults to
  `defaultLim("mz", "medium")` (see
  [limits](https://rickhelmus.github.io/patRoon/reference/limits.md)).

- `fixedIsolationWindow` The fixed isolation window (in *m/z*) to use
  when collecting MS/MS precursor related data. Set to `FALSE` (default)
  to use the isolation window as defined in the raw data, `NA` to
  determine the isolation window automatically, or a single or two-sized
  `numeric` to use a fixed (symmetrical or asymmetrical) isolation
  window.
