/*!
 * \file SimSystem.h
 * \brief The simulated sample: species/states, transition kinetics, background, box
 *        geometry, and the fluorophore population.
 *
 * Fluorophores may be provided three ways (combinable): a multi-channel integer
 * emitter grid (primary, from a TIFF read in Python), explicit discrete emitters,
 * or an open-volume expected population (stationary-focus FCS, molecules injected
 * across the box surface). Per-particle static/mobile is a flag; the species D
 * governs the step size when mobile. Additive; does not modify existing tttrlib.
 */
#ifndef TTTRLIB_SIMSYSTEM_H
#define TTTRLIB_SIMSYSTEM_H

#include <cstdint>
#include <vector>
#include "SimSpecies.h"
#include "SimVectorGrid.h"

namespace tttrlib {

/// A single point fluorophore instance.
struct SimEmitter {
    double x = 0, y = 0, z = 0;    ///< position (µm)
    int species = 0;               ///< species/state index
    bool mobile = false;           ///< diffuses (with species D) when true
};

/*!
 * \brief Defines what is in the simulated volume.
 *
 * State/species transitions use N×N (row-major, i→j) rate matrices: `k_rad` is
 * intensity-dependent (scaled by excitation at runtime — FRET/photo-induced) and
 * `k_nrad` is spontaneous. `n_species()` must equal the matrix dimension.
 */
class SimSystem {
public:
    // --- species / kinetics -----------------------------------------------------
    /// @brief Adds a species, that is one state a molecule can be in, and gives its index.
    ///
    /// The population, the emitters and the rate matrices name a species by this index. The species
    /// is copied: a later change of `s` does not reach the system.
    /// @param s the species: diffusion coefficient, brightness per channel, decay pattern, anisotropy
    /// @return index of the species, counted from 0 in the order of the calls
    int add_species(const SimSpecies& s) { species_.push_back(s); return int(species_.size()) - 1; }
    /// @brief Number of species added so far.
    /// @return number of species; the rate matrices have this many rows and columns
    int n_species() const { return int(species_.size()); }
    /// @brief The species in the order they were added.
    /// @return list of SimSpecies; in Python a tuple of copies, so a change of an element does not
    /// reach the system
    const std::vector<SimSpecies>& species() const { return species_; }

    /// N×N transition rate matrices (row-major, i→j). Sizes must be n_species²·.
    void set_rate_matrices(std::vector<double> k_rad, std::vector<double> k_nrad) {
        k_rad_ = std::move(k_rad); k_nrad_ = std::move(k_nrad);
    }
    /// @brief Rates of the transitions that the excitation light drives, as given to set_rate_matrices().
    ///
    /// The value at i x n_species() + j is the rate from species i to species j. The engine multiplies
    /// it by the excitation intensity at the place of the molecule.
    /// @return n_species() x n_species() rates, row after row (per time unit of SimIntegrator.dt, at the
    /// excitation intensity 1); empty when not set, and then there are no such transitions
    const std::vector<double>& k_rad() const { return k_rad_; }
    /// @brief Rates of the transitions that happen by themselves, with and without light, as given
    /// to set_rate_matrices().
    ///
    /// The value at i x n_species() + j is the rate from species i to species j.
    /// @return n_species() x n_species() rates, row after row (per time unit of SimIntegrator.dt);
    /// empty when not set, and then there are no such transitions
    const std::vector<double>& k_nrad() const { return k_nrad_; }

    /// Background count rate per detection channel.
    void set_background(std::vector<double> q_bg) { q_bg_ = std::move(q_bg); }
    /// @brief Background count rate of each detection channel, as given to set_background().
    /// @return one rate per channel (counts per time unit of SimIntegrator.dt; kHz when that unit is
    /// the millisecond); empty when not set. A channel without a value has no background
    const std::vector<double>& background() const { return q_bg_; }

    /// Micro-time (FLIM) decay pattern for background photons (e.g. scatter/IRF or a
    /// flat "dark" distribution) so background carries a realistic micro-time instead
    /// of 0. `set_background_decay` broadcasts one pattern to all channels;
    /// `set_background_decays` gives one per channel. Empty vector => background micro-time 0.
    void set_background_decay(const SimDecay& d) { bg_decays_.assign(1, d); }
    /// @brief Sets the decay patterns from which the micro times of background photons are drawn,
    /// one per detection channel.
    ///
    /// A list with exactly one pattern is used for all channels. A channel without a pattern, or
    /// with an empty one, gets the micro time 0 for its background photons.
    /// @param d list of SimDecay; element j belongs to channel j
    void set_background_decays(std::vector<SimDecay> d) { bg_decays_ = std::move(d); }
    /// @brief The decay patterns of the background photons, as given to set_background_decay() or
    /// set_background_decays().
    /// @return list of SimDecay: one pattern for all channels, or one per channel; empty when not
    /// set, and then background photons have the micro time 0
    const std::vector<SimDecay>& background_decays() const { return bg_decays_; }

    // --- geometry ---------------------------------------------------------------
    /// @brief Sets the size of the simulated volume: an ellipsoid around the origin, where the focus is.
    ///
    /// The molecules of a population (set_population) start inside the ellipsoid, new ones enter
    /// through its surface, and a molecule that leaves it is removed. Without a population the box
    /// is not used: emitters at given positions are not held inside it.
    /// @param box_xy half axis of the ellipsoid along x and y (µm); default 2.0
    /// @param box_z half axis of the ellipsoid along z (µm); default 4.0
    void set_box(double box_xy, double box_z) { box_xy_ = box_xy; box_z_ = box_z; }
    /// @brief Half axis of the simulated volume along x and y (see set_box).
    /// @return half axis (µm); default 2.0
    double box_xy() const { return box_xy_; }
    /// @brief Half axis of the simulated volume along z (see set_box).
    /// @return half axis (µm); default 4.0
    double box_z() const { return box_z_; }

    // --- fluorophore population -------------------------------------------------
    /// Open-volume FCS: expected number of molecules of a species (surface-flux injection).
    void set_population(int species, double expected_count);
    /// @brief Mean number of molecules in the box for each species, as given to set_population().
    /// @return one mean number per species index, up to the largest index that was set (molecules);
    /// 0 for a species in between that was not set; empty when no population is set
    const std::vector<double>& population() const { return population_; }

    /// Add one explicit discrete emitter.
    void add_fluorophore(double x, double y, double z, int species, bool mobile = false) {
        emitters_.push_back(SimEmitter{x, y, z, species, mobile});
    }
    /// Add many discrete emitters (xyz length 3n; species/mobile length n, mobile may be null).
    void set_positions(const double* xyz, int n, const int* species, const uint8_t* mobile);

    /*!
     * \brief Populate discrete emitters from a multi-channel INT grid ("single emitters").
     *
     * Channel semantics: `ch0` = emitter count in the voxel, `ch1` = species index
     * (default 0 if absent), `ch2` = mobile flag (default 0/static if absent).
     * Voxels expand into `count` point emitters at the voxel centre; the grid
     * spacing/origin set the µm frame. Data is row-major with x fastest within a
     * channel, channels outermost: `data[(c*nz + iz)*ny*nx + iy*nx + ix]`.
     */
    void set_emitter_grid(const int* data, int nch, int nz, int ny, int nx,
                          double dx, double dy, double dz,
                          double x0, double y0, double z0);

    /// Binding-friendly overload taking a flat (channel-outermost) int vector.
    void set_emitter_grid(const std::vector<int>& data, int nch, int nz, int ny, int nx,
                          double dx, double dy, double dz,
                          double x0, double y0, double z0) {
        set_emitter_grid(data.data(), nch, nz, ny, nx, dx, dy, dz, x0, y0, z0);
    }

    /// @brief The fluorophores with a given start position, as added with add_fluorophore() or
    /// set_emitter_grid().
    ///
    /// Each one has x, y, z (µm), the index of its species and the flag mobile. Python cannot read
    /// this list.
    /// @return list of SimEmitter, in the order they were added
    const std::vector<SimEmitter>& emitters() const { return emitters_; }

    // --- flow field ---------------------------------------------------------------
    /// @brief Sets the velocity field that carries the mobile molecules along, on top of diffusion.
    ///
    /// A species follows the field multiplied by its v_scale. A field on a grid must cover the whole
    /// box when a population is set, and the fastest step per time window must stay below a quarter
    /// of the grid spacing; SimEngine raises an error otherwise.
    /// @param f the field (µm per time unit of SimIntegrator.dt); an empty field means no flow
    void set_flow_field(const SimVectorGrid& f) { flow_ = f; }
    /// @brief The velocity field, as given to set_flow_field().
    /// @return the field (µm per time unit of SimIntegrator.dt); an empty field when none is set
    const SimVectorGrid& flow_field() const { return flow_; }
    /// @brief Says whether a velocity field is set.
    /// @return true when a field is set that is not empty, also when its velocity is 0 everywhere
    bool has_flow() const { return !flow_.empty(); }

    /// Occlusion mask: 0 = freely accessible, 1 = impermeable. Stored as *occlusion*
    /// (not accessibility) because SimGrid::at returns 0 outside the lattice, so
    /// "outside the mask" must read as free — the inverted spelling would put an
    /// invisible wall around the mask.
    void set_occlusion(const SimGrid& occ) { occ_ = occ; has_occ_ = true; }
    /// @brief The occlusion mask, as given to set_occlusion().
    ///
    /// Where the mask is 0 a molecule moves freely; where it is 1 or more a molecule cannot go. A
    /// value between 0 and 1 stops a step with that probability. Outside the grid the mask is 0.
    /// @return the mask (positions in µm); an empty grid when none is set
    const SimGrid& occlusion() const { return occ_; }
    /// @brief Says whether an occlusion mask is set.
    /// @return true after set_occlusion() was called, also with an empty grid
    bool has_occlusion() const { return has_occ_; }

private:
    std::vector<SimSpecies> species_;
    std::vector<double> k_rad_, k_nrad_, q_bg_, population_;
    std::vector<SimDecay> bg_decays_;
    std::vector<SimEmitter> emitters_;
    double box_xy_ = 2.0, box_z_ = 4.0;
    SimVectorGrid flow_;
    SimGrid occ_;
    bool has_occ_ = false;
};

} // namespace tttrlib

#endif // TTTRLIB_SIMSYSTEM_H
