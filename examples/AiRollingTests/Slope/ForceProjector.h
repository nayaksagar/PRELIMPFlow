// ---------------------------------------------------------------------
//
// Copyright (c) 2014 - 2021 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// ---------------------------------------------------------------------
// Modifications by Sagar Nayak (2025), distributed under the same
// 3-clause BSD license as IBAMR.
// 
// Modifications are build upon the original IBAMR codebase developed by
// the IBAMR developers.
// ---------------------------------------------------------------------

/////////////////////// INCLUDE GUARD ////////////////////////////////////

#ifndef included_ForceProjector
#define included_ForceProjector

///////////////////////////// INCLUDES ///////////////////////////////////

#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>
#include <ConstraintIBMethod.h>
#include <PatchHierarchy.h>
#include <SideVariable.h>
#include <VariableContext.h>

#include <string>

namespace IBTK
{
/*!
 * Pre processing call back function to be hooked into IBAMR::INSStaggeredHierachyIntegrator class.
 *
 * \param current_time is the time at t_n.
 * \param new_time is the time at t_n+1 = t_n + dt.
 * \param cycle_num is the cycle of predictor-corrector scheme.
 * \param ctx is the pointer to IBTK::ForceProjector class object.
 */

void
callForceProjectorCallBackFunction(const double current_time, const double new_time, const int cycle_num, void* ctx);

/*
    Wall class allows the user to define new walls (be it domain walls
    or walls within the domain) for the ForceProjector class.
*/
class Wall {
public:
    std::vector<IBTK::Vector3d> corners;
    int direction; // 0 for x, 1 for y, 2 for z
    std::string name;

    Wall(std::vector<IBTK::Vector3d> corners_,
         const std::string& name_)
        : corners(corners_), name(name_){}
};

/*!
 * \brief Class ForceProjector is a utility class which projects force from
 * Lagrangian points onto the background mesh.
 *
 */
class ForceProjector
{
public:
    /*!
     * \brief Constructor.
     */
    ForceProjector(const std::string& object_name,
                   IBTK::LDataManager* lag_data_manager,
                   SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM> > patch_hierarchy,
                   SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db,
                   IBAMR::ConstraintIBMethod* constraint_ib_method,
                   const std::string solver_type = "STAGGERED", std::vector<double> rp_sum = {1.0}, int num_of_particles = 1);

    /*!
     * \brief Destructor.
     */
    ~ForceProjector();

    /*!
     * \brief Register the name of Lagrangian quantities to be used to calculate forces on Lagrangian
     * points.
     */
    void registerLagrangianQuantityName(const std::string& lag_quantity_name);

    void registerLagrangianQuantitiesName(const std::vector<std::string>& lag_quantities_name);

    /*!
     * \brief Register volume associated with each material point.
     */
    void associateVolumeElement(const double vol_lag_pt);

    /*!
     * \brief Calculate forcing on Lagrangian points.
     */
    void calculateLagrangianBodyForce(const double new_time, const double current_time);

    /*!
     * \brief Spread the Lagrangian forcing on the background mesh.
     */
    void calculateEulerianBodyForce(const double new_time, const double current_time);

    /*!
     *  \brief Get the patch index associated with Eulerian force.
     */
    inline int getEulerianForcePatchDataIndex() const
    {
        return d_body_force_idx;
    } // getEulerianForcePatchDataIndex

    /*!
     * \brief Set wall particle info.
     */
    void setParticlesInfo(int num_wallParticles, std::vector<IBTK::Vector3d> wallParticle_com, std::vector<double> wallParticle_rad,
                          std::vector<int> wallParticle_tag, std::vector<double> particle_rad, std::vector<int> particle_tag)
    {
        this->num_wallParticles = num_wallParticles;
        this->wallParticle_com = wallParticle_com;
        this->wallParticle_rad = wallParticle_rad;
        this->wallParticle_tag = wallParticle_tag;
        this->particle_rad = particle_rad;
        this->particle_tag = particle_tag;
    }

    void registerWalls(std::vector<Wall> walls)
    {
        this->walls = walls;
    }

    void sendIterationNum(int iteration_num)
    {
        this->iteration_num = iteration_num;
    }
    void sendTimeStepSize(double dt)
    {
        this->d_cfd_dt = dt;
    }
    void setForceProjectorParameters(std::vector<double> rp_sum, int num_of_particles, bool restarted)
    {
        this->d_rp_sum = rp_sum;
        this->d_num_of_particles = num_of_particles;
        this->d_restarted = restarted;
    }
    void countMarkers();

private:
    int iteration_num;
    bool d_restarted;
    int num_wallParticles;
    int d_num_of_particles;
    std::vector<Wall> walls;
    std::vector<int> markerCount;
    std::vector<std::pair<int, int>> lag_idx_range;
    std::vector<double> wallParticle_rad, particle_rad;
    std::vector<int> wallParticle_tag, particle_tag; 
    std::vector<IBTK::Vector3d> wallParticle_com;

    /*!
     * \brief Default constructor is not implemented and should not be used.
     */
    ForceProjector();

    /*!
     * Default assignment operator is not implemented and should not be used.
     */
    ForceProjector& operator=(const ForceProjector& that);

    /*!
     * \brief Default copy constructor is not implemented and should not be used.
     */
    ForceProjector(const ForceProjector& from);

    /*!
     * \brief Get the values from input_db.
     */
    void getFromInput(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> input_db);

    /*!
     * Name of this object.
     */
    std::string d_object_name;

    /*!
     * Pointer to LDataManager.
     */
    IBTK::LDataManager* d_lag_data_manager;

    /*!
     * Pointer to Patch Hierarchy.
     */
    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM> > d_patch_hierarchy;

    /*!
     * Pointer to ConstraintIBMethod
     */
    IBAMR::ConstraintIBMethod* d_constraint_ib_method;

    /*!
     * Fluid solver type.
     */
    std::string d_solver_type;

    /*!
     * Pointer to Lagrangian force data.
     */
    std::vector<SAMRAI::tbox::Pointer<IBTK::LData> > d_lag_force, d_lag_pp_repulsion_force;

    /*!
     *  Variables and variable context associated with calculating Eulerian force.
     */
    SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM> > d_body_force_var;
    SAMRAI::tbox::Pointer<SAMRAI::hier::VariableContext> d_body_force_context;
    int d_body_force_idx;

    /*!
     * Name of Lagrangian quantities to be used in calculating forces.
     */
    std::vector<std::string> d_lag_quantities_name;

    /*!
     * Volume associated with each element.
     */
    double d_vol_lag_pt;

    /*!
     * Densities of fluid and body.
     */
    double d_rho_fluid, d_rho_body;

    /*!
     * Gravitational force constants.
     */
    SAMRAI::tbox::Array<double> d_grav_const;

    /*!
     * Sum of distance vectors of lagrangian points.
     */
    std::vector<double> d_rp_sum;

    //Hertzian collision parameters
    double d_Y, d_nu, d_gamma, d_friction_coeff, d_rolling_friction, d_coeff_rest, d_dissipation_constant;
    double d_dem_dt, d_cfd_dt;
    double d_kroll, d_gamma_roll;
    int d_cfd_dem_coupling_interval;
    int d_dem_print;
    std::string d_dem_type, d_simulation_type, d_rolling_friction_model;

    //structure properties
    std::vector<IBTK::Vector3d> particle_phi;
    std::vector<IBTK::Vector3d> particle_force;
    std::vector<IBTK::Vector3d> particle_torque;


    std::vector<std::vector<double>> structure_COM;
    std::vector<std::vector<double>> structure_vel;
    std::vector<std::vector<double>> structure_omega;


    void poschelDEM(const int total_dem_iterations, int finest_ln);
    void cundallDEM(const int total_dem_iterations, int finest_ln);
}; // ForceProjector

} // namespace IBTK

#endif // #ifndef included_ForceProjector
