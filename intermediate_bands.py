
import os

from mp_api.client import MPRester
import numpy as np
from scipy.signal import find_peaks, peak_widths
from scipy.ndimage import gaussian_filter1d
from tqdm import tqdm
import pandas as pd
import warnings
warnings.filterwarnings('ignore')

MP_API_KEY = os.environ.get("MP_API_KEY", "")
MAX_BAND_GAP = 3.0 #حداکثر گاف
NUM_ELEMENTS = 2 #binary
ENERGY_WINDOW = (-3.0, 3.0) #Range of energy between -3 and 3 eV from the ferm level
MAX_BANDWIDTH = 1.0#narrowband
DOS_THRESHOLD_FACTOR = 0.05
MAX_E_ABOVE_HULL = 0.1 #برای پایداری
SMOOTH_SIGMA = 1.0  #میزان هموارسازی

RADIOACTIVE_ELEMENTS = {
    "Tc", "Pm", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th",
    "Pa", "U", "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es",
    "Fm", "Md", "No", "Lr"
}
#استخراج چگال داده ها
def extract_total_density(dos_doc):
    densities = getattr(dos_doc, "densities", None)
    if densities is None:
        return None
    try:
        if isinstance(densities, (np.ndarray, list)):
            return np.array(densities)
        elif isinstance(densities, dict):
            for key in ("1", "total", "TOTAL", "Total"):
                if key in densities:
                    return np.array(densities[key])
            if densities:
                return np.array(next(iter(densities.values())))
    except Exception:
        pass
    return None

def analyze_dos_for_intermediate_bands(dos_doc):
    if dos_doc.efermi is None:
        return []
    efermi = float(dos_doc.efermi)
    total_density = extract_total_density(dos_doc)
    if total_density is None:
        return []

    #compute relative energies(E-Ef)
    energies = np.array(dos_doc.energies)
    rel_energies = energies - efermi
    # برای تبدیل پهنا از index به eV بکار می اید جلوتر
    energy_spacing = np.mean(np.diff(energies))

    # کاهش نویز داده ها چون ممکنه قله کاذب بده و یا محاسبه bandwidth
    total_density_smooth = gaussian_filter1d(total_density, sigma=SMOOTH_SIGMA)

    #now we need to identify peaks as in article has said for IB, which should be narrow and near fermi level
    threshold = max(DOS_THRESHOLD_FACTOR * total_density_smooth.max(), 1e-4)
    #Putting a minimum limit for DOS threshold to avoid false peak
    peaks, properties = find_peaks(total_density_smooth, height=threshold)#finding peaks above the threshold
    if len(peaks) == 0:
        return []

    widths_result = peak_widths(total_density_smooth, peaks, rel_height=0.5)#عرض پیک ها در نیمه
    widths = widths_result[0] * energy_spacing #با این ضرب از ایندکس تبدیل به eV شد
    left_ips = widths_result[2]#interpolated index
    right_ips = widths_result[3]
    detected_bands = []
    FERMI_WINDOW = 0.5  # اطراف فرمی رو بررسی کنیم 0.5eV
    GAP_THRESHHOLD = threshold  # برای سنجش اینکه اطراف پیک در گپ است

    for i, peak_idx in enumerate(peaks):
        start_idx = min(max(int(left_ips[i]), 0), len(rel_energies) - 1)
        end_idx = min(max(int(right_ips[i]), 0), len(rel_energies) - 1)
        start_energy = rel_energies[start_idx]
        end_energy = rel_energies[end_idx]
        bandwidth = widths[i]
        peak_density = properties['peak_heights'][i]

        center_energy = rel_energies[peak_idx]#to check how far is it from fermi level
        if abs(center_energy) > FERMI_WINDOW:
            #حالا میگم اگر خیلی از فرمی دور باشه احتمالا VB یا CB باشه
            continue

        #50 points around the peak are checked to ensure DOS drops to near zero around it(so it's really in the gap)
        left_region = total_density_smooth[max(0, peak_idx - 50):peak_idx]
        right_region = total_density_smooth[peak_idx:min(len(total_density_smooth), peak_idx + 50)]
        min_left = np.min(left_region) if len(left_region) > 0 else 0
        min_right = np.min(right_region) if len(right_region) > 0 else 0
        if min_left > GAP_THRESHHOLD or min_right > GAP_THRESHHOLD:
            continue

        if bandwidth > MAX_BANDWIDTH:
            continue


        if (ENERGY_WINDOW[0] <= start_energy <= ENERGY_WINDOW[1] and
                ENERGY_WINDOW[0] <= end_energy <= ENERGY_WINDOW[1] and
                bandwidth <= MAX_BANDWIDTH):
            detected_bands.append({
                "start_rel_efermi": float(start_energy),
                "end_rel_efermi": float(end_energy),
                "width_eV": float(bandwidth),
                "peak_density": float(peak_density),
                "center_energy": float(rel_energies[peak_idx])
            })

    return detected_bands

#استخراج مواد binary و پایدار
def main():
    if not MP_API_KEY:
        raise SystemExit(
            "MP_API_KEY is not set. Export it first, e.g.\n"
            "  export MP_API_KEY='your_key_here'\n"
            "Get a free key at https://materialsproject.org/api"
        )
    results = []
    with MPRester(MP_API_KEY) as mpr:
        print(" Searching for binary materials with narrow intermediate bands...")
        # getting all data in one searching
        docs = mpr.materials.summary.search(
            num_elements =NUM_ELEMENTS,
            band_gap=(0.0, MAX_BAND_GAP),
            energy_above_hull=(0.0, MAX_E_ABOVE_HULL),
            fields=["material_id", "formula_pretty", "elements", "band_gap", "energy_above_hull"]
        )[:100]
        # radioactive excluding
        candidate_docs = []
        for doc in docs:
            elements = set(str(el) for el in doc.elements)
            if not (elements & RADIOACTIVE_ELEMENTS):
                candidate_docs.append(doc)

        print(f" Found {len(candidate_docs)} candidate binary materials (after radioactive filter)")



        for doc in tqdm(candidate_docs, desc="Analyzing materials"):
            try:
                dos_data = mpr.get_dos_by_material_id(doc.material_id)
                intermediate_bands = analyze_dos_for_intermediate_bands(dos_data)


                if intermediate_bands and len(intermediate_bands) ==1:
                    results.append({
                        "material_id": doc.material_id,
                        "formula": doc.formula_pretty,
                        "band_gap": getattr(doc, "band_gap", None),
                        "energy_above_hull": getattr(doc, "energy_above_hull", None),
                        "elements": [str(el) for el in doc.elements],
                        "intermediate_bands": intermediate_bands,
                    })
            except Exception as e:
                print(f" Skipping {doc.formula_pretty} ({doc.material_id}) due to error: {e}")
                continue
            # saving data
    if results:
        output_data = []
        for result in results:
            for band in result['intermediate_bands']:
                output_data.append({
                    "material_id": result['material_id'],
                    "formula": result['formula'],
                    "band_gap": result['band_gap'],
                    "energy_above_hull": result['energy_above_hull'],
                    "elements": "-".join(result['elements']),
                    "band_center_energy": band['center_energy'],
                    "band_width": band['width_eV'],
                    "peak_density": band['peak_density']
                })
        df = pd.DataFrame(output_data)
        df.to_csv("intermediate_band.csv", index=False)
        print("\n Results saved to 'intermediate_band.csv'")
        print(f" Found {len(results)} materials with narrow intermediate bands")
        # Results
        print(f"\n Sample materials found:")
        for i, result in enumerate(results[:5]):
            print(f" {i + 1}. {result['formula']} - {len(result['intermediate_bands'])} band(s)")

    else:
        print(" No materials with one intermediate bands found.")
    return results

if __name__ == "__main__":
     main()


