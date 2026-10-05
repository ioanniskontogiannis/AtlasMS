

from matchms import Fragments
import numpy as np
import statistics
import ms_entropy as me

def get_precursor_intensity_score(precursor_intensity): 
    """
    Returns the score according to the intensity of the precursor.
    The lower it is the best fragmentation there is, resulting in a better score.
    """
    if precursor_intensity is None or precursor_intensity < 0.25:
        return 1
    elif precursor_intensity >= 0.25 and precursor_intensity < 0.6:
        return (0.60 - precursor_intensity) / (0.60 - 0.25)
    else:
        return 0

def is_generic_loss(pair, precursor_mz, ppm = 5):
    """
    Determine whether a fragment corresponds to a known neutral loss.

    Parameters
    ----------
    pair : tuple or list
        Fragment peak represented as (m/z, intensity).
    precursor_mz : float
        Precursor ion m/z value.
    ppm : float, optional
        Mass tolerance in parts-per-million for matching neutral losses.

    Returns
    -------
    bool
        True if the computed loss matches a known neutral loss within tolerance.
    """
    generic_losses = [17.027, 18.011, 27.011, 27.995, 28.019, 29.998, 30.011, 32.026, 33.988, 35.977, 43.990, 45.993, 46.005, 63.962, 63.998, 71.037, 74.019,
                      79.957, 79.966, 80.965, 81.045, 81.972, 97.977, 121.020, 127.912, 130.063, 132.042, 146.058, 146.069, 162.053, 163.030, 164.068, 176.032,
                            194.043, 203.079, 221.090, 248.053, 250.062, 266.064, 307.084]
    loss = precursor_mz - pair[0]

    for generic_loss in generic_losses:
        tolerance = generic_loss * ppm * 1e-6
        if abs(loss - generic_loss) <= tolerance:
            return True

    return False


def remove_isotopes(pairs, mz_tol=0.001, iso_spacing=1.003355, max_iso=3):
    """
    Remove isotopic peaks from a sorted list of (mz, intensity) pairs.
    Keeps only the highest-intensity peak in each isotope cluster.
    """
    peaks = pairs  # already sorted
    N = len(peaks)

    used = set()
    main_indices = []

    for i in range(N):
        if i in used:
            continue

        mz_i, int_i = peaks[i]
        cluster = [i]

        # Search for isotopes: M+1, M+2, M+3
        for k in range(1, max_iso + 1):
            target = mz_i + k * iso_spacing

            # Because peaks are sorted, we can break early
            for j in range(i + 1, N):
                mz_j, int_j = peaks[j]

                if abs(mz_j - target) <= mz_tol:
                    cluster.append(j)
                    used.add(j)
                elif mz_j > target + mz_tol:
                    break

        # Pick the highest-intensity peak as the main one
        main_idx = None
        main_intensity = -1

        for idx in cluster:
            intensity = peaks[idx][1]
            if intensity > main_intensity:
                main_intensity = intensity
                main_idx = idx

        main_indices.append(main_idx)


    return [peaks[i] for i in main_indices]


def get_informative_peaks(pairs, precursor_mz):
    # 1. Remove isotopes first
    cleaned_pairs = remove_isotopes(pairs)

    # 2. Select informative peaks
    informative_peaks = []
    for pair in cleaned_pairs:
        if pair[1] >= 0.05 and not is_generic_loss(pair, precursor_mz):
            informative_peaks.append(pair)

    # 3. Score based on count
    k = len(informative_peaks)

    if k == 0:
        score = 0
    elif k == 1:
        score = 0.2
    elif k == 2:
        score = 0.4
    elif k == 3:
        score = 0.6
    elif k == 4:
        score = 0.8
    else:
        score = 1.0

    return informative_peaks, score



def mz_range_binning(informative_peaks, precursor_mz):
    """
    Compute the binning score for an MS/MS spectrum by checking how many
    of five equal-width m/z bins contain at least one informative peak.

    The m/z range is fixed from 50 Da up to the precursor m/z. This range
    is divided into 5 equal bins using numpy.linspace. Each informative
    peak is assigned to a bin if its m/z value falls within that bin's
    boundaries. Peaks outside the [50, precursor_mz] range are ignored.

    Parameters
    ----------
    informative_peaks : list of (mz, intensity)
       
    precursor_mz : float

    Returns
    -------
    float
        The binning score, computed as:
            (# of bins containing ≥ 1 peak) / 5
        The score ranges from 0.0 to 1.0.
    """

    min_mz = 50
    max_mz = precursor_mz
    bins = np.linspace(min_mz, max_mz, 6)
    bins_with_peaks = set()

    for peak in informative_peaks:
        if peak[0] <  min_mz or peak[0] > max_mz:
            continue

        for i in range(5):
            if bins[i] <= peak[0] <= bins[i+1]:
                bins_with_peaks.add(i)
            else:
                continue
    binning_score = len(bins_with_peaks) / 5
    return binning_score


def get_mz_clutterfree_score(pairs, small_gap=0.1):
    """
    Compute the m/z clutter‑free score for an MS/MS spectrum using a
    small‑gap spacing metric.

    The score is computed as:
        mz_score = 1 - (number_of_small_gaps / total_number_of_gaps)
    and clipped to the range [0, 1].

    Parameters
    ----------
    pairs : list of (mz, intensity)
        A list of peak tuples. Only the m/z values are used for
        computing spacing. The list must contain at least two peaks
        to produce a non‑zero score.

    small_gap : float, optional
        Threshold (in Da) defining what counts as a "small" m/z gap.
        Gaps smaller than this value are considered clutter. Default
        is 0.1 Da.

    Returns
    -------
    float
        The m/z clutter‑free score in the range [0, 1]. Higher values
        indicate cleaner spacing (fewer small gaps). A value of 0 is
        returned if fewer than two peaks are provided.
    """


    if len(pairs) < 2:
        return 0.0

    # 1) m/z spacing clutter
    mz_values = np.array([mz for mz, inten in pairs], dtype=float)
    mz_values = np.sort(mz_values)

    gaps = np.diff(mz_values)
    total_gaps = len(gaps)

    # Count how many gaps are "too small" → indicates dense clutter
    small_gaps = np.sum(gaps < small_gap)

    # Many small gaps → clutter → low score
    mz_score = 1.0 - (small_gaps / total_gaps)
    mz_score = float(np.clip(mz_score, 0.0, 1.0))

    return mz_score

def get_intensity_clutterfree_score(pairs):
    """
    Compute the intensity clutter‑free score for an MS/MS spectrum using
    a median absolute deviation (MAD)–based metric.

    This score quantifies how much the peak intensities vary around their
    median. Spectra where most peaks have similar intensities (low MAD)
    are considered cluttered, while spectra with more diverse intensities
    (high MAD) are considered cleaner.

    The score is defined as:
        int_score = MAD / median_intensity
    and clipped to the range [0, 1].

    Parameters
    ----------
    pairs : list of (mz, intensity)
        A list of peak tuples. Only the intensity values are used for
        computing the MAD‑based clutter score.

    Returns
    -------
    float
        The intensity clutter‑free score in the range [0, 1]. Higher
        values indicate cleaner intensity variation. A small numerical
        stabilizer (1e‑9) is added to the denominator to avoid division
        by zero when the median intensity is extremely small.
    """
 
    # 2) intensity clutter (MAD-based)
    intensities = np.array([inten for mz, inten in pairs], dtype=float)

    median_intensity = np.median(intensities)

    # compute absolute deviations from the median
    deviations = np.abs(intensities - median_intensity)

    # Step 3: MAD = median of those deviations
    mad_intensity = np.median(deviations)

    # Larger MAD → intensities vary → cleaner spectrum
    # Smaller MAD → intensities similar → clutter
    int_score = mad_intensity / (median_intensity + 1e-9)
    int_score = float(np.clip(int_score, 0.0, 1.0))

    return int_score


def get_peak_count_score(pairs):
    """
    Compute a peak‑count–based quality score for an MS/MS spectrum.

    This metric evaluates how many peaks exceed a minimum intensity
    threshold (0.05). Spectra with a moderate number of meaningful peaks
    are considered higher quality, while spectra with too few or too many
    peaks receive lower scores.

    Scoring logic:
        - 3 to 100 qualifying peaks → score = 1.0
        - 101 to 500 qualifying peaks → score = 0.5
        - otherwise (0–2 peaks or >500 peaks) → score = 0.0

    Parameters
    ----------
    pairs : list of (mz, intensity)
        A list of peak tuples. Only the intensity values are used for
        determining whether a peak qualifies (intensity ≥ 0.05).

    Returns
    -------
    float
        The peak count score in {0.0, 0.5, 1.0}, reflecting whether the
        spectrum has an appropriate number of meaningful peaks.
    """

    count = 0
    for pair in pairs:
        if pair[1] >= 0.05:
            count += 1
        else:
            continue
    if count >= 3 and count <= 100:
        return 1
    elif count > 100 and count <= 500:
        return 0.5
    else:
        return 0



# def create_quality_score(spectrum):
#     precursor_mz = spectrum.get('precursor_mz')
#     pairs = Fragments(mz=spectrum.peaks.mz, intensities=spectrum.peaks.intensities)

#     ppm = 5
#     precursor_mz_tolerance = precursor_mz * ppm * 1e-6

#     # Find precursor intensity (max intensity among peaks within tolerance)
#     precursor_intensity = None
#     for mz, inten in pairs:
#         if abs(precursor_mz - mz) <= precursor_mz_tolerance:
#             if precursor_intensity is None or inten > precursor_intensity:
#                 precursor_intensity = inten

#     # -------------------------
#     # Hard rule 1: too few peaks
#     # -------------------------
#     if len(pairs) < 3:
#         return (0.0, 0, 0, 0, 0, 0, 0, 0)

#     # -------------------------
#     # Hard rule 2: precursor too intense
#     # -------------------------
#     if precursor_intensity is not None and precursor_intensity >= 0.60:
#         return (0.0, 0, 0, 0, 0, 0, 0, 0)


#     # -------------------------
#     # Compute all component scores
#     # -------------------------
#     precursor_intensity_score = get_precursor_intensity_score(precursor_intensity)
#     informative_peaks, informative_peak_score = get_informative_peaks(
#         pairs=pairs, precursor_mz=precursor_mz
#     )
#     binning_score = mz_range_binning(informative_peaks, precursor_mz)
#     mz_clutterfree_score = get_mz_clutterfree_score(pairs=pairs)
#     intensity_clutterfree_score = get_intensity_clutterfree_score(pairs=pairs)
#     entropy_score = get_entropy_score(pairs=pairs)
#     peak_count_score = get_peak_count_score(pairs=pairs)

#     # Weighted final score
#     quality_score = (
#         0.05 * precursor_intensity_score +
#         0.08 * informative_peak_score +
#         0.10 * binning_score +
#         0.25 * intensity_clutterfree_score +
#         0.20 * mz_clutterfree_score +
#         0.30 * entropy_score +
#         0.02 * peak_count_score
#     )

#     return (
#         quality_score,
#         precursor_intensity_score,
#         informative_peak_score,
#         binning_score,
#         intensity_clutterfree_score,
#         mz_clutterfree_score,
#         entropy_score,
#         peak_count_score
#     )

def get_entropy_score(pairs, low=0.4, high=0.8):
    N = len(pairs)
    if N <= 1:
        return 0.0

    raw_entropy = me.calculate_spectral_entropy(pairs)
    entropy_norm = raw_entropy / np.log(N)

    # Too simple: [0, low] → from 0 to 1 linearly
    if entropy_norm <= low:
        return entropy_norm / low

    # Middle zone: (low, 0.6) → perfect score
    if low < entropy_norm < 0.6:
        return 1.0

    # Good zone: [0.6, high] → from 1 to 0 linearly
    if 0.6 <= entropy_norm <= high:
        return (entropy_norm - 0.6) / (high - 0.6)

    # Noise: > high → 0
    return 0.0

def get_normalized_entropy(pairs):
    N = len(pairs)
    if N <= 1:
        return 0.0

    raw_entropy = me.calculate_spectral_entropy(pairs)
    entropy_norm = raw_entropy / np.log(N)

    return entropy_norm

def create_quality_score(spectrum):
    """
    Compute the full MS/MS spectrum quality score by combining multiple
    independent quality criteria into a single weighted metric.

    The function extracts the precursor m/z and peak list, identifies the
    precursor intensity (using a ±5 ppm tolerance), applies hard rules to
    filter out invalid spectra, computes all component scores, and finally
    combines them into a weighted quality score with an entropy‑based
    penalty.

    Hard rules
    ----------
    1. Spectra with fewer than 3 peaks receive a score of 0.
    2. Spectra where the precursor peak intensity is ≥ 0.60 receive a score of 0.

    Component scores
    ----------------
    - precursor_intensity_score : evaluates how strong the precursor peak is
    - informative_peak_score    : counts peaks above noise and outside precursor window
    - binning_score             : measures m/z coverage across 5 equal bins
    - intensity_clutterfree_score : MAD‑based intensity variation metric
    - mz_clutterfree_score      : small‑gap spacing metric for m/z clutter
    - normalized_entropy        : spectral entropy (0–1)
    - peak_count_score          : evaluates number of meaningful peaks

    Final score
    -----------
    The weighted score is computed as:

        quality_score =
            0.02 * precursor_intensity_score +
            0.06 * informative_peak_score +
            0.10 * binning_score +
            0.45 * intensity_clutterfree_score +
            0.35 * mz_clutterfree_score +
            0.02 * peak_count_score

    A 30% penalty is applied if normalized entropy ≥ 0.8:

        quality_score *= 0.70

    Parameters
    ----------
    spectrum : matchms.Spectrum
        A processed MS/MS spectrum containing peak m/z values, intensities,
        and precursor information.

    Returns
    -------
    tuple
        A tuple containing:
        (
            quality_score,
            precursor_intensity_score,
            informative_peak_score,
            binning_score,
            intensity_clutterfree_score,
            mz_clutterfree_score,
            normalized_entropy,
            peak_count_score
        )
        The first element is the final weighted score; the remaining
        elements are the individual component scores.
    """

    precursor_mz = spectrum.get('precursor_mz')
    pairs = Fragments(mz=spectrum.peaks.mz, intensities=spectrum.peaks.intensities)


    precursor_mz_tolerance = 0.8

    # Find precursor intensity
    precursor_intensity = None
    for mz, inten in pairs:
        if abs(precursor_mz - mz) <= precursor_mz_tolerance:
            if precursor_intensity is None or inten > precursor_intensity:
                precursor_intensity = inten

    # Hard rule 1: too few peaks
    if len(pairs) < 3:
        return (0.0, 0, 0, 0, 0, 0, 0, 0)

    # Hard rule 2: precursor too intense
    if precursor_intensity is not None and precursor_intensity >= 0.60:
        return (0.0, 0, 0, 0, 0, 0, 0, 0)

    # Component scores
    precursor_intensity_score = get_precursor_intensity_score(precursor_intensity)
    informative_peaks, informative_peak_score = get_informative_peaks(
        pairs=pairs, precursor_mz=precursor_mz
    )
    binning_score = mz_range_binning(informative_peaks, precursor_mz)
    mz_clutterfree_score = get_mz_clutterfree_score(pairs=pairs)
    intensity_clutterfree_score = get_intensity_clutterfree_score(pairs=pairs)
    normalized_entropy = get_normalized_entropy(pairs=pairs)
    peak_count_score = get_peak_count_score(pairs=pairs)

    # Weighted final score (entropy removed)
    quality_score = (
        0.05 * precursor_intensity_score +
        0.05 * informative_peak_score +
        0.07 * binning_score +
        0.45 * intensity_clutterfree_score +
        0.35 * mz_clutterfree_score +
        0.03 * peak_count_score
    )

    # 30% penalty for high entropy (keep 70% of score)
    if normalized_entropy >= 0.8:
        quality_score *= 0.70

    return (
        quality_score,
        precursor_intensity_score,
        informative_peak_score,
        binning_score,
        intensity_clutterfree_score,
        mz_clutterfree_score,
        normalized_entropy,
        peak_count_score
    )



