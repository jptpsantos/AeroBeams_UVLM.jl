# Strain spectrogram of saved Pazy LCO root-strain histories; no aeroelastic
# solver is loaded.
# Run from the repository root with
# julia --project=lib/WingPropellerUVLM/examples lib/WingPropellerUVLM/dev/pazy/plot_pazy_LCO_spectrogram.jl
if !isdefined(@__MODULE__,:PazyLCOSpectrogram)
    include(joinpath(@__DIR__,"PazyLCOSpectrogram.jl"))
end
using .PazyLCOSpectrogram: pazy_strain_stft,plot_pazy_LCO_spectrogram

# Run to process
angle_of_attack_deg = 5.0 # Selects the latest saved run for this angle.
input_directory = nothing # nothing: latest saved run at angle_of_attack_deg.
plot_branches = :upsweep # :upsweep, :downsweep or :both

spectrogram_results = plot_pazy_LCO_spectrogram(;
    angle_of_attack_deg,input_directory,plot_branches,
    window_seconds=1.0,overlap=0.95,
    frequency_limits=(0.0,100.0),color_limits=(-40.0,60.0),
    detrend=:linear,reference_strain_ue=1.0,
    airspeed_limits=:auto,save_spectra=false)
