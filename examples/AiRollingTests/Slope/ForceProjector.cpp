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

/////////////////////////////////////// INCLUDES ///////////////////////////////////////////

#include "Box.h"
#include "ForceProjector.h"
#include "Patch.h"
#include "PatchLevel.h"
#include "VariableDatabase.h"
#include "tbox/Array.h"
#include "tbox/PIO.h"
#include "ibtk/IBTK_MPI.h"

#include "ibamr/namespaces.h"

namespace IBTK
{
    void
    callForceProjectorCallBackFunction(const double current_time, const double new_time, const int cycle_num, void *ctx)
    {
        static ForceProjector *ptr_forceprojector = static_cast<ForceProjector *>(ctx);
        if (cycle_num == 0)
        {
            ptr_forceprojector->calculateLagrangianBodyForce(new_time, current_time);
            ptr_forceprojector->calculateEulerianBodyForce(new_time, current_time);
        }

        return;

    } // callForceProjectorCallBackFunction

    ForceProjector::ForceProjector(const std::string &object_name,
                                   LDataManager *lag_data_manager,
                                   Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                                   Pointer<Database> input_db,
                                   ConstraintIBMethod *constraint_ib_method,
                                   const std::string solver_type, std::vector<double> rp_sum, int num_of_particles)
        : d_object_name(object_name),
          d_lag_data_manager(lag_data_manager),
          d_patch_hierarchy(patch_hierarchy),
          d_constraint_ib_method(constraint_ib_method),
          d_solver_type(solver_type),
          d_lag_pp_repulsion_force(),
          d_grav_const(NDIM)
    { 
        // put some default values.
        d_rho_fluid = 1.0;
        d_rho_body = 1.0;

        // Initialize  variables & variable contexts associated with Eulerian forces.
        VariableDatabase<NDIM> *var_db = VariableDatabase<NDIM>::getDatabase();
        d_body_force_context = var_db->getContext(d_object_name + "::BODYFORCE");
        if (d_solver_type == "STAGGERED")
            d_body_force_var = new SideVariable<NDIM, double>(d_object_name + "::BodyForce_sc_var");
        if (d_solver_type == "COLLOCATED")
            d_body_force_var = new CellVariable<NDIM, double>(d_object_name + "::BodyForce_cc_var", NDIM);
        d_body_force_idx = var_db->registerVariableAndContext(d_body_force_var, d_body_force_context, d_lag_data_manager->getGhostCellWidth());

        getFromInput(input_db);

        return;

    } // ForceProjector

    ForceProjector::~ForceProjector()
    {
        // intentionally left blank
        return;

    } //~ForceProjector

    void
    ForceProjector::getFromInput(Pointer<Database> input_db)
    {
        d_rho_fluid = input_db->getDoubleWithDefault("rho_fluid", d_rho_fluid);
        d_rho_body = input_db->getDoubleWithDefault("rho_body", d_rho_body);
        d_grav_const = input_db->getDoubleArray("gravitational_constant");

        // Hertzian model
        d_Y = input_db->getDouble("Y");
        d_nu = input_db->getDouble("nu");
        d_friction_coeff = input_db->getDouble("friction_coeff");
        d_rolling_friction = input_db->getDouble("rolling_friction");
        d_dissipation_constant = input_db->getDouble("dissipation_constant");
        d_coeff_rest = input_db->getDouble("coeff_restitution");
        d_simulation_type = input_db->getStringWithDefault("simulation_type", "wet");
        d_dem_type = input_db->getStringWithDefault("dem_type","cundall");
        d_dem_print = input_db->getIntegerWithDefault("dem_print_interval", 0);
        d_dem_dt = input_db->getDouble("dem_dt");
        d_rolling_friction_model = input_db->getStringWithDefault("rolling_friction_model", "none");
        d_cfd_dem_coupling_interval = input_db->getInteger("cfd_dem_coupling_interval");
        d_kroll = input_db->getDoubleWithDefault("kroll", 0.0);
        d_gamma_roll = input_db->getDoubleWithDefault("gamma_roll", 0.0);

        if(std::strcmp(d_simulation_type.c_str(), "dry")==0) d_rho_fluid = 0.0;

        return;

    } // getFromInput

    void
    ForceProjector::registerLagrangianQuantityName(const std::string &lag_quantity_name)
    {
        registerLagrangianQuantitiesName(std::vector<std::string>(1, lag_quantity_name));

        return;

    } // registerLagrangianQuantityName

    void
    ForceProjector::registerLagrangianQuantitiesName(const std::vector<std::string> &lag_quantities_name)
    {
        const unsigned size = lag_quantities_name.size();
        for (unsigned i = 0; i < size; ++i)
        {
            d_lag_quantities_name.push_back(lag_quantities_name[i]);
        }

        return;

    } // registerLagrangianQuantitiesName

    void
    ForceProjector::associateVolumeElement(const double vol_lag_pt)
    {
        d_vol_lag_pt = vol_lag_pt;

        return;

    } // associateVolumeElement

    void
    ForceProjector::countMarkers()
    {   
        const int coarsest_ln = 0;
        const int finest_ln = d_patch_hierarchy->getFinestLevelNumber();
        std::vector<Pointer<LData>> x_coord(finest_ln + 1, Pointer<LData>(NULL));
        x_coord[finest_ln] = d_lag_data_manager->getLData("X", finest_ln);
        markerCount.resize(d_num_of_particles, 0);
        lag_idx_range.resize(d_num_of_particles, std::pair<int, int>(0, 0));
        for(int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_lag_data_manager->levelContainsLagrangianData(ln))
                continue;
            
            const std::vector<int> structIDs = d_lag_data_manager->getLagrangianStructureIDs(ln);
            const size_t structs_on_this_ln = structIDs.size();

            //map struct_no to particle_index
            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                for(size_t struct_no = 0; struct_no < structs_on_this_ln; ++struct_no)
                {
                    if(structIDs[struct_no] == particle_index)
                    {
                        lag_idx_range[particle_index] = d_lag_data_manager->getLagrangianStructureIndexRange(structIDs[struct_no], ln);
                    }
                }
                markerCount[particle_index] = lag_idx_range[particle_index].second - lag_idx_range[particle_index].first;
            }
        }

        return;
    } //countMarkers

    void
    ForceProjector::calculateLagrangianBodyForce(const double /*new_time*/, const double /*current_time*/)
    {   
        // Run DEM only at specified intervals (to-do: check for intervals other than 1)
        if(iteration_num % d_cfd_dem_coupling_interval != 0) return;

        // Count markers only once at the beginning of the simulation
        // or when the simulation is restarted
        if(iteration_num == 0 || d_restarted)
        {
            d_restarted = false;
            countMarkers(); // counts the number of markers in each particle and lag_idx_range of each particle
        }
        const int coarsest_ln = 0;
        const int finest_ln = d_patch_hierarchy->getFinestLevelNumber();
        d_lag_force.clear();
        d_lag_pp_repulsion_force.clear();

        d_lag_force.resize(finest_ln + 1);
        d_lag_pp_repulsion_force.resize(finest_ln + 1);
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            if (!d_lag_data_manager->levelContainsLagrangianData(ln))
                continue;
            d_lag_force[ln] = d_lag_data_manager->createLData(d_object_name + "::lag_force_data", ln, NDIM, false);
            d_lag_pp_repulsion_force[ln] =
                d_lag_data_manager->createLData(d_object_name + "::lag_pp_repulsion_force_data", ln, NDIM, false);
        }
        
        /*
            Send particle positions, velocity & acceleration to DEM function
            It runs total_dem_iterations number of DEM iterations
            every iteration consists of prediction, force calculation, correction
            it returns final position, velocity, acceleration, force, torque
            update structureCOM, structure_vel, structure_omega along with marker position
        */
        
        // Get the centers of mass of the structures
        structure_COM = d_constraint_ib_method->getCurrentStructureCOM();
        structure_vel = d_constraint_ib_method->getCurrentCOMVelocity();
        structure_omega = d_constraint_ib_method->getCurrentRotVelocity();

        // reinitialize particle data
        particle_phi.assign(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        particle_force.assign(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        particle_torque.assign(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));

        // DEM
        std::vector<IBTK::Vector3d> Force(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> T(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<double> TorqueForce(d_num_of_particles, 0.0);  //force generated due to torque

        // save particle position before dem
        std::vector<std::vector<double>> particleCOM_beforeDEM = structure_COM;
        const int total_dem_iterations = static_cast<int>(std::ceil(d_cfd_dt / d_dem_dt));

        if(std::strcmp(d_dem_type.c_str(),"poschel")==0) 
            poschelDEM(total_dem_iterations, finest_ln); // Brilliantov and Poschel + Tsuji + Luding/EPSD
        else
            cundallDEM(total_dem_iterations, finest_ln);  // Cundall and Strack + Tsuji + Luding/EPSD
        Force = particle_force;
        T = particle_torque;
        
        //update marker position
        std::vector<Pointer<LData>> x_coord(finest_ln + 1, Pointer<LData>(NULL));
        x_coord[finest_ln] = d_lag_data_manager->getLData("X", finest_ln);
        for(int particle_index = 0; particle_index < d_num_of_particles; ++particle_index)
        {
            TorqueForce[particle_index] = T[particle_index].norm()/d_rp_sum[particle_index];
            Eigen::Matrix3d rotationMatrix = Eigen::Matrix3d::Identity();
            double angle = particle_phi[particle_index].norm();
            if(angle > 1e-12)
            {
                Eigen::Vector3d axis = particle_phi[particle_index].normalized();
                rotationMatrix = Eigen::AngleAxisd(angle, axis).toRotationMatrix();
            }
            
            IBTK::Vector3d particle_COM;
            IBTK::Vector3d particle_omega;
            for(int d = 0; d < NDIM; ++d) 
            {
                particle_COM[d] = structure_COM[particle_index][d];
                particle_omega[d] = structure_omega[particle_index][d];
            }

            for(int ln = coarsest_ln; ln<= finest_ln; ++ln)
            {
                if (!d_lag_data_manager->levelContainsLagrangianData(ln))
                continue;

                // Get pointer to LData corresponding to lagrangian force.
                boost::multi_array_ref<double, 2> &X_data = *x_coord[ln]->getLocalFormVecArray();
                boost::multi_array_ref<double, 2> &F_data = *d_lag_force[ln]->getLocalFormVecArray();
                const Pointer<LMesh> mesh = d_lag_data_manager->getLMesh(ln);
                const std::vector<LNode *> &local_nodes = mesh->getLocalNodes();
                
                for(const auto& node_idx : local_nodes)
                {
                    const int lag_idx = node_idx->getLagrangianIndex();
                    // this still seems to be an inefficient way. if lag_idx == local_idx then we can skip this condition.
                    // Even if lag_idx!=local_idx, we can map the lag_idx to local_idx at the start of simulation
                    // but the thing is local_idx should not change with time
                    if(lag_idx >= lag_idx_range[particle_index].first && lag_idx < lag_idx_range[particle_index].second)
                    {
                        const int local_idx = node_idx->getLocalPETScIndex();
                        double *const X = &X_data[local_idx][0];
                        double *const F = &F_data[local_idx][0];
                        Eigen::Vector3d r_local;
                        for(int d = 0; d < 3; ++d) r_local[d] = X[d] - particleCOM_beforeDEM[particle_index][d];
                        Eigen::Vector3d rotationaMatrix_into_r = rotationMatrix * r_local;
                        // update marker position 
                        for(int d = 0; d < 3; ++d)
                        {
                            X[d] = structure_COM[particle_index][d] + rotationaMatrix_into_r[d];
                        }
                        // add gravity
                        for (int d = 0; d < NDIM; ++d) F[d] = (d_rho_body - d_rho_fluid) * d_grav_const[d] * d_vol_lag_pt;

                        // add force
                        for (int d = 0; d < NDIM; ++d) F[d] += Force[particle_index][d] / markerCount[particle_index];

                        // add force due to torque
                        if(particle_omega.norm() > 1.0e-12)
                        {
                            IBTK::Vector3d rotationAxis = {particle_omega[0]/particle_omega.norm(), particle_omega[1]/particle_omega.norm(), particle_omega[2]/particle_omega.norm()};

                            // position vector (of Lagrangian point) relative to the center of mass of the particle
                            const double rx = X[0] - particle_COM[0];
                            const double ry = X[1] - particle_COM[1];
                            const double rz = X[2] - particle_COM[2];
                            const double r = std::sqrt(rx*rx + ry*ry + rz*rz);
                            IBTK::Vector3d rp = {rx/r, ry/r, rz/r};

                            IBTK::Vector3d tp = TorqueForce[particle_index] * rp.cross(rotationAxis) / rp.cross(rotationAxis).norm();
                            for (int d = 0; d < NDIM; ++d) F[d] += tp[d];
                        }     
                    }
                }
                x_coord[ln]->restoreArrays();
                d_lag_force[ln]->restoreArrays();
                d_lag_pp_repulsion_force[ln]->restoreArrays();
            }

        } // update marker position

        return;

    } // calculateLagrangianBodyForce

    void
    ForceProjector::calculateEulerianBodyForce(const double /*new_time*/, const double current_time)
    {
        // allocate patch data for Eulerian forcing.
        const int coarsest_ln = 0;
        const int finest_ln = d_patch_hierarchy->getFinestLevelNumber();
        for (int ln = coarsest_ln; ln <= finest_ln; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = d_patch_hierarchy->getPatchLevel(ln);
            if (level->checkAllocated(d_body_force_idx))
                level->deallocatePatchData(d_body_force_idx);
            level->allocatePatchData(d_body_force_idx, current_time);

            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                Pointer<Patch<NDIM>> patch = level->getPatch(p());
                if (d_solver_type == "STAGGERED")
                {
                    Pointer<SideData<NDIM, double>> body_force_data = patch->getPatchData(d_body_force_idx);
                    body_force_data->fill(0.0);
                }
                else if (d_solver_type == "COLLOCATED")
                {
                    Pointer<CellData<NDIM, double>> body_force_data = patch->getPatchData(d_body_force_idx);
                    body_force_data->fill(0.0);
                }
                else
                {
                    TBOX_ERROR("ForceProjector::calculateEulerianBodyForce() "
                               << "UNKNOWN SOLVER ENCOUNTERED" << std::endl);
                }

            } // iterate over patches

        } // all levels.

        // spread the lagrangian force from finest level to the finest level.
        std::vector<Pointer<LData>> F_data(finest_ln + 1, Pointer<LData>(NULL));
        std::vector<Pointer<LData>> X_data(finest_ln + 1, Pointer<LData>(NULL));

        // Fill in the above vectors at the finest level.
        F_data[finest_ln] = d_lag_force[finest_ln];
        X_data[finest_ln] = d_lag_data_manager->getLData("X", finest_ln);

        // Spread the deformation velocities.
        d_lag_data_manager->spread(d_body_force_idx, F_data, X_data, (RobinPhysBdryPatchStrategy *)NULL);
        return;

    } // calculateEulerianBodyForce
        
    void
    ForceProjector::poschelDEM(const int total_dem_iterations, int finest_ln)
    {
        // create particle data
        std::vector<IBTK::Vector3d> particle_pos(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> particle_vel(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> particle_omega(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));

        // wall particle data
        std::vector<IBTK::Vector3d> wallParticle_vel(num_wallParticles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> wallParticle_omega(num_wallParticles, IBTK::Vector3d(0.0, 0.0, 0.0));

        for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
        {
            for(int d = 0; d < NDIM; ++d)
            {
                particle_pos[particle_index][d] = structure_COM[particle_index][d];
                particle_vel[particle_index][d] = structure_vel[particle_index][d];
                particle_omega[particle_index][d] = structure_omega[particle_index][d];
            }   
        }

        particle_pos.insert(particle_pos.end(), wallParticle_com.begin(), wallParticle_com.end());
        particle_vel.insert(particle_vel.end(), wallParticle_vel.begin(), wallParticle_vel.end());
        particle_omega.insert(particle_omega.end(), wallParticle_omega.begin(), wallParticle_omega.end());
        //todo: particle_tag and particle_rad are repeatedly formed, can we create them once ?
        particle_tag.insert(particle_tag.end(), wallParticle_tag.begin(), wallParticle_tag.end());
        particle_rad.insert(particle_rad.end(), wallParticle_rad.begin(), wallParticle_rad.end());

        //translational terms
        std::vector<IBTK::Vector3d> rtd2(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rtd3(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rtd4(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        
        //rotational terms
        std::vector<IBTK::Vector3d> rot_rtd2(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rot_rtd3(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rot_rtd4(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));

        std::ofstream dem_out;
        dem_out.open("ParticlesDump/dem_out.dat");
        double dem_time = 0.0;
        int num_walls = walls.size();

        std::vector<std::vector<IBTK::Vector3d>> Mrk(
            d_num_of_particles,
            std::vector<IBTK::Vector3d>(
                d_num_of_particles+num_wallParticles+num_walls,
                IBTK::Vector3d(0.0, 0.0, 0.0)
            )
        );
        IBTK::Vector3d theta_roll = IBTK::Vector3d::Zero();
        for(int dem_iter = 0; dem_iter < total_dem_iterations; dem_iter++)
        {
            // set particle force to zero and predict pos, vel, omega, rtd2, rtd3
            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                particle_force[particle_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                particle_torque[particle_index] = IBTK::Vector3d(0.0, 0.0, 0.0);

                // prediction
                double a1 = d_dem_dt;
                double a2 = a1 * d_dem_dt / 2.0;
                double a3 = a2 * d_dem_dt / 3.0;
                double a4 = a3 * d_dem_dt / 4.0;
                for(int d = 0; d < 3; d++)
                {
                    if(dem_iter < 1500000 && d == 0) continue;
                    particle_pos[particle_index][d] += a1 * particle_vel[particle_index][d] + a2 * rtd2[particle_index][d] + a3 * rtd3[particle_index][d] + a4 * rtd4[particle_index][d];
                    particle_vel[particle_index][d] += a1 * rtd2[particle_index][d] + a2 * rtd3[particle_index][d]  + a3 * rtd4[particle_index][d];
                    rtd2[particle_index][d] += a1 * rtd3[particle_index][d]  + a2 * rtd4[particle_index][d];
                    rtd3[particle_index][d] += a1 * rtd4[particle_index][d];
                }

                if(dem_iter == 1500000)
                {
                    particle_vel[particle_index] += IBTK::Vector3d(100.0*std::cos(10.0*M_PI/180.0), 100.0*std::sin(10.0*M_PI/180.0), 0.0);
                }

                // rotational
                particle_phi[particle_index] += a1 * particle_omega[particle_index] + a2 * rot_rtd2[particle_index] + a3 * rot_rtd3[particle_index] + a4 * rot_rtd4[particle_index];
                particle_omega[particle_index] += a1 * rot_rtd2[particle_index] + a2 * rot_rtd3[particle_index]  + a3 * rot_rtd4[particle_index];
                rot_rtd2[particle_index] += a1 * rot_rtd3[particle_index]  + a2 * rot_rtd4[particle_index];
                rot_rtd3[particle_index] += a1 * rot_rtd4[particle_index];

            }
            
            // compute forces
            IBTK::Vector3d saveRollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                // particle-particle interaction
                for(int neigh_part_index = particle_index + 1; neigh_part_index < d_num_of_particles + num_wallParticles; neigh_part_index++)
                {
                    if(particle_tag[neigh_part_index] == 0 && !d_lag_data_manager->getLagrangianStructureIsActivated(neigh_part_index,finest_ln)) continue;

                    IBTK::Vector3d d = particle_pos[particle_index] - particle_pos[neigh_part_index];
                    double dist = d.norm();
                    double overlap = particle_rad[particle_index] + particle_rad[neigh_part_index] - dist;
                    IBTK::Vector3d en = d / dist;

                    if(overlap <= 0.0)
                    {
                        Mrk[particle_index][neigh_part_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                        continue; // no overlap, no force
                    }

                    double reff = (particle_rad[particle_index] * particle_rad[neigh_part_index]) /
                                (particle_rad[particle_index] + particle_rad[neigh_part_index]);
                
                    // relative velocity
                    IBTK::Vector3d vr = particle_vel[particle_index] - particle_vel[neigh_part_index];
                    // normal componet of relative velocity
                    IBTK::Vector3d vn = (vr.dot(en))*en;
                    // tangential component of relative velocity
                    IBTK::Vector3d vt = vr - vn;

                    /*----------------------------- Normal Force ------------------------------------------*/
                    double overlapDot = -en.dot(vr);
                    double fn_scalar = 2.0/3 * d_Y * std::sqrt(reff)/(1.0-d_nu*d_nu) * std::sqrt(overlap) *(overlap + d_dissipation_constant * overlapDot);
                    if (fn_scalar < 0.0) fn_scalar = 0.0;
                    IBTK::Vector3d fn = fn_scalar * en;
                    /*----------------------------- Normal Force ------------------------------------------*/
                    

                    /*----------------------------- Tangential Force ------------------------------------------*/
                    // rotational contribution
                    IBTK::Vector3d wr = particle_rad[particle_index] * particle_omega[particle_index] +
                                        particle_rad[neigh_part_index] * particle_omega[neigh_part_index];
                
                    IBTK::Vector3d vtrel = vt - wr.cross(en);
                
                    IBTK::Vector3d et = IBTK::Vector3d::Zero();
                    if (vtrel.norm() > 1.0e-12) et = vtrel.normalized();
                    
                    double contact_radius = std::sqrt(overlap*reff);
                    double Eeff = 2.0*((1.0-d_nu*d_nu)/d_Y); // bug: assumes both particles are of same material
                    Eeff = 1.0/Eeff;
                    double knd = 4.0/3 * Eeff * contact_radius;
                    double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                    double mass_neigh = 4.0/3.0 * M_PI * std::pow(particle_rad[neigh_part_index],3) * d_rho_body;
                    double meff = mass * mass_neigh / (mass + mass_neigh);
                    d_gamma = -2.0 * std::sqrt(5.0/6) * std::log(d_coeff_rest)/std::sqrt(M_PI*M_PI + std::log(d_coeff_rest)*std::log(d_coeff_rest)) * std::sqrt(3.0/2 * knd * meff);
                    IBTK::Vector3d ft = -d_gamma * vtrel;
                    // Coulumb's friction limit
                    ft = -1.0 * std::min(d_friction_coeff * fn.norm(), ft.norm()) * et;
                    /*----------------------------- Tangential Force ------------------------------------------*/
                               

                    /*-------------------- Total force & torque (before rolling) -------------------*/
                    IBTK::Vector3d f_total = fn + ft;
                    particle_force[particle_index] += f_total;
                
                    IBTK::Vector3d radVec = -1.0 * (particle_rad[particle_index] - 0.5*overlap) * en; // radius pointing from center to contact point
                    particle_torque[particle_index] += radVec.cross(ft);
                    /*-------------------- Total force & torque (before rolling) -------------------*/


                    /*-------------------- Rolling -----------------------------------*/
                    IBTK::Vector3d rollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
                    if(std::strcmp(d_rolling_friction_model.c_str(), "Luding") == 0)
                    {
                        IBTK::Vector3d vroll = -reff * (particle_omega[particle_index] - particle_omega[neigh_part_index]).cross(en);
                        IBTK::Vector3d displacement_roll = vroll * d_dem_dt;
                        IBTK::Vector3d Froll = d_kroll * displacement_roll - d_gamma_roll * vroll;

                        // Coulomb's friction limit for rolling
                        IBTK::Vector vroll_dir = IBTK::Vector3d::Zero();
                        if (vroll.norm() > 1.0e-12) vroll_dir = vroll.normalized(); 
                        Froll = std::min(d_rolling_friction * fn.norm(), Froll.norm()) * vroll_dir;
                        
                        rollingTorque = (reff*en).cross(Froll);
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else if(std::strcmp(d_rolling_friction_model.c_str(), "EPSD") == 0)
                    {
                        theta_roll = (particle_omega[particle_index] - particle_omega[neigh_part_index]) * d_dem_dt;
                        // spring torque
                        bool full_mobilization = false;
                        double kr = 2.25 * knd * d_rolling_friction * d_rolling_friction  * reff * reff;
                        Mrk[particle_index][neigh_part_index] += -1.0 * kr * theta_roll;
                        if((Mrk[particle_index][neigh_part_index]).norm() > d_rolling_friction * reff * fn.norm())
                        {
                            full_mobilization = true;
                            Mrk[particle_index][neigh_part_index] = -1.0 * d_rolling_friction * reff * fn.norm() * theta_roll.normalized();
                        }
                        
                        // viscous damping torque
                        double I1 = 1.0/2.0 * mass * particle_rad[particle_index] * particle_rad[particle_index];
                        double I2 = 1.0/2.0 * mass_neigh * particle_rad[neigh_part_index] * particle_rad[neigh_part_index];
                        double Ir = 1.0/(I1 + mass * particle_rad[particle_index] * particle_rad[particle_index]);
                        Ir += 1.0/(I2 + mass_neigh * particle_rad[neigh_part_index] * particle_rad[neigh_part_index]);
                        Ir = 1.0/Ir;
                        double Cr_crit = 2.0 * std::sqrt(Ir * kr);
                        double Cr = 0.3 * Cr_crit;
                        IBTK::Vector3d Mrd = -1.0 * 0.0 * Cr * (particle_omega[particle_index]); // 0.0 is intentionally kept
                        if(!full_mobilization)
                            Mrd = -1.0 * Cr * (particle_omega[particle_index] - particle_omega[neigh_part_index]);
                        
                        rollingTorque = Mrk[particle_index][neigh_part_index] + Mrd;
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else //none
                    {
                        rollingTorque = IBTK::Vector3d::Zero();
                    }
                    /*-------------------- Rolling ------------------------------------*/

                    /*--------------------- Accounting neighboring particle --------------------------*/
                    if(particle_tag[neigh_part_index] == 0 && d_lag_data_manager->getLagrangianStructureIsActivated(neigh_part_index,finest_ln)) // 0 means particle, 1,2,3 means wall particles
                    {
                        particle_force[neigh_part_index] -= f_total;
                        radVec = (particle_rad[neigh_part_index] - 0.5*overlap) * en; // for neighbouring particle en is already pointing from center to contact point
                        particle_torque[neigh_part_index] -= radVec.cross(ft);
                        particle_torque[neigh_part_index] -= rollingTorque;
                    }
                    /*--------------------- Accounting neighboring particle --------------------------*/

                } // neighbouring particle loop
                
                
                // wall-particle interaction
                int dem_entity_index = d_num_of_particles + num_wallParticles;
                for(const Wall& wall : walls)
                {
                    IBTK::Vector3d P1 = wall.corners[0], P2 = wall.corners[1], P3 = wall.corners[2], P4 = wall.corners[3];
                    // this computation is intentionally kept here
                    double A = (P2[1] - P1[1]) * (P3[2] - P1[2]) - (P2[2] - P1[2]) * (P3[1] - P1[1]);
                    double B = (P2[2] - P1[2]) * (P3[0] - P1[0]) - (P2[0] - P1[0]) * (P3[2] - P1[2]);
                    double C = (P2[0] - P1[0]) * (P3[1] - P1[1]) - (P2[1] - P1[1]) * (P3[0] - P1[0]);
                    double D = -(A * P1[0] + B * P1[1] + C * P1[2]);
                    double planeValueAtParticleCenter = A * particle_pos[particle_index][0] + B * particle_pos[particle_index][1] + C * particle_pos[particle_index][2] + D; //Value of the plane at paticle_pos
                    double dist = std::abs(planeValueAtParticleCenter) / std::sqrt(A*A + B*B + C*C);
                    double overlap = particle_rad[particle_index] - dist;
                    
                    if(overlap <= 0.0)
                    {
                        Mrk[particle_index][dem_entity_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                        dem_entity_index++;
                        continue; // no overlap, no force
                    }

                    bool lessThanX = (particle_pos[particle_index][0] + particle_rad[particle_index]) < std::min({P1[0], P2[0], P3[0], P4[0]}) ? true : false;
                    bool moreThanX = (particle_pos[particle_index][0] - particle_rad[particle_index]) > std::max({P1[0], P2[0], P3[0], P4[0]}) ? true : false;
                    bool lessThanY = (particle_pos[particle_index][1] + particle_rad[particle_index]) < std::min({P1[1], P2[1], P3[1], P4[1]}) ? true : false;
                    bool moreThanY = (particle_pos[particle_index][1] - particle_rad[particle_index]) > std::max({P1[1], P2[1], P3[1], P4[1]}) ? true : false;
                    bool lessThanZ = (particle_pos[particle_index][2] + particle_rad[particle_index]) < std::min({P1[2], P2[2], P3[2], P4[2]}) ? true : false;
                    bool moreThanZ = (particle_pos[particle_index][2] - particle_rad[particle_index]) > std::max({P1[2], P2[2], P3[2], P4[2]}) ? true : false;

                    if(lessThanX || moreThanX || lessThanY || moreThanY || lessThanZ || moreThanZ) continue; // no interaction possible

                    double reff = particle_rad[particle_index];
                    IBTK::Vector3d wallNormal = IBTK::Vector3d(A, B, C).normalized();
                    IBTK::Vector3d en = wallNormal * (planeValueAtParticleCenter/std::abs(planeValueAtParticleCenter));

                    // relative velocity
                    IBTK::Vector3d  vr = particle_vel[particle_index];
                    // normal component of relative velocity
                    IBTK::Vector3d vn = (vr.dot(en))*en;
                    // tangential component of relative velocity
                    IBTK::Vector3d vt = vr - vn;

                    /*----------------------------- Normal Force ------------------------------------------*/
                    double overlapDot = -en.dot(vr);
                    double fn_scalar = 2.0/3 * d_Y * std::sqrt(reff)/(1.0-d_nu*d_nu) * std::sqrt(overlap) *(overlap + d_dissipation_constant * overlapDot);
                    if (fn_scalar < 0.0) fn_scalar = 0.0;
                    IBTK::Vector3d fn = fn_scalar * en;
                    /*----------------------------- Normal Force ------------------------------------------*/

                    
                    /*----------------------------- Tangential Force ------------------------------------------*/
                    // rotational contribution
                    IBTK::Vector3d wr = particle_rad[particle_index] * particle_omega[particle_index];
                
                    IBTK::Vector3d vtrel = vt - wr.cross(en);
                
                    IBTK::Vector3d et = IBTK::Vector3d::Zero();
                    if (vtrel.norm() > 1.0e-12) et = vtrel.normalized();
                    
                    double contact_radius = std::sqrt(overlap*reff);
                    double Eeff = 2.0*((1.0-d_nu*d_nu)/d_Y); // bug: assumes both particles are of same material
                    Eeff = 1.0/Eeff;
                    double knd = 4.0/3 * Eeff * contact_radius;
                    double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                    double meff = mass;
                    d_gamma = -2.0 * std::sqrt(5.0/6) * std::log(d_coeff_rest)/std::sqrt(M_PI*M_PI + std::log(d_coeff_rest)*std::log(d_coeff_rest)) * std::sqrt(3.0/2 * knd * meff);
                    IBTK::Vector3d ft = -d_gamma * vtrel;
                    // Coulumb's friction limit
                    ft = -1.0 * std::min(d_friction_coeff * fn.norm(), ft.norm()) * et;
                    /*----------------------------- Tangential Force ------------------------------------------*/


                    /*-------------------- Total force & torque (before rolling) -------------------*/
                    IBTK::Vector3d f_total = fn + ft;
                    particle_force[particle_index] += f_total;
                
                    IBTK::Vector3d radVec = -1.0 * (particle_rad[particle_index] - 0.5*overlap) * en; // radius pointing from center to contact point
                    particle_torque[particle_index] += radVec.cross(ft);
                    /*-------------------- Total force & torque (before rolling) -------------------*/


                    /*-------------------- Rolling -----------------------------------*/
                    IBTK::Vector3d rollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
                    if(std::strcmp(d_rolling_friction_model.c_str(), "Luding") == 0)
                    {
                        IBTK::Vector3d vroll = -reff * (particle_omega[particle_index]).cross(en);
                        IBTK::Vector3d displacement_roll = vroll * d_dem_dt;
                        IBTK::Vector3d Froll = d_kroll * displacement_roll - d_gamma_roll * vroll;

                        // Coulomb's friction limit for rolling
                        IBTK::Vector vroll_dir = IBTK::Vector3d::Zero();
                        if (vroll.norm() > 1.0e-12) vroll_dir = vroll.normalized(); 
                        Froll = std::min(d_rolling_friction * fn.norm(), Froll.norm()) * vroll_dir;
                        
                        rollingTorque = (reff*en).cross(Froll);
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else if(std::strcmp(d_rolling_friction_model.c_str(), "EPSD") == 0)
                    {
                        theta_roll = (particle_omega[particle_index]) * d_dem_dt;
                        // spring torque
                        bool full_mobilization = false;
                        double kr = 2.25 * knd * d_rolling_friction * d_rolling_friction  * reff * reff;
                        Mrk[particle_index][dem_entity_index] += -1.0 * kr * theta_roll;
                        if((Mrk[particle_index][dem_entity_index]).norm() > d_rolling_friction * reff * fn.norm())
                        {
                            full_mobilization = true;
                            Mrk[particle_index][dem_entity_index] = -1.0 * d_rolling_friction * reff * fn.norm() * (theta_roll.normalized());
                        }
                        
                        // viscous damping torque
                        double I1 = 1.0/2.0 * mass * particle_rad[particle_index] * particle_rad[particle_index];
                        double Ir = 1.0/(I1 + mass * particle_rad[particle_index] * particle_rad[particle_index]);
                        Ir = 1.0/Ir;
                        double Cr_crit = 2.0 * std::sqrt(Ir * kr);
                        double Cr = 0.3 * Cr_crit;
                        IBTK::Vector3d Mrd = -1.0 * 0.0 * Cr * (particle_omega[particle_index]); // 0.0 is intentionally kept
                        if(!full_mobilization)
                            Mrd = -1.0 * Cr * (particle_omega[particle_index]);
                        
                        rollingTorque = Mrk[particle_index][dem_entity_index] + Mrd;
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else //none
                    {
                        rollingTorque = IBTK::Vector3d::Zero();
                    }
                    /*-------------------- Rolling ------------------------------------*/

                    saveRollingTorque = rollingTorque;
                    dem_entity_index ++;
                } // walls

            } // particle loop

            // correct
            IBTK::Vector3d corr;
            IBTK::Vector3d new_lin_acc;
            IBTK::Vector3d new_rot_acc;
            IBTK::Vector3d gravity = IBTK::Vector3d(d_grav_const[0], d_grav_const[1], d_grav_const[2]);
            double dtrez = 1.0 / d_dem_dt;
            const double coeff0 = (19.0/90.0) * (d_dem_dt * d_dem_dt / 2.0);
            const double coeff1 = (3.0/4.0) * (d_dem_dt / 2.0);
            const double coeff3 = (1.0/2.0) * (3.0 * dtrez);
            const double coeff4 = (1.0/12.0) * (12.0 * (dtrez * dtrez));

            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                double moment_of_inertia = 1.0/2.0 * mass * std::pow(particle_rad[particle_index],2);

                new_lin_acc = 1.0/mass * (particle_force[particle_index] + (d_rho_body-d_rho_fluid)*4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3)* gravity);
                new_rot_acc = 1.0/moment_of_inertia * particle_torque[particle_index];

                corr = new_lin_acc - rtd2[particle_index];
                particle_pos[particle_index] += coeff0 * corr;
                particle_vel[particle_index] += coeff1 * corr;
                rtd2[particle_index] = new_lin_acc;
                rtd3[particle_index] += coeff3 * corr;
                rtd4[particle_index] += coeff4 * corr;

                corr = new_rot_acc - rot_rtd2[particle_index];
                particle_phi[particle_index] += coeff0 * corr;
                particle_omega[particle_index] += coeff1 * corr;
                rot_rtd2[particle_index] = new_rot_acc;
                rot_rtd3[particle_index] += coeff3 * corr;
                rot_rtd4[particle_index] += coeff4 * corr;
            }    // particle loop

            dem_time += d_dem_dt;
            // write to file
            if(std::strcmp(d_simulation_type.c_str(), "dry")==0 && (dem_iter % d_dem_print == 0 /*|| (dem_iter+1) % d_dem_print == 0*/))
            {
                std::cout << dem_iter << std::endl;
                dem_out << dem_time << "\n";
                for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
                {
                    dem_out << particle_index << "\t" << particle_pos[particle_index][0] << "\t" << particle_pos[particle_index][1] << "\t" << particle_pos[particle_index][2] << "\t";
                    dem_out << particle_vel[particle_index][0] << "\t" << particle_vel[particle_index][1] << "\t" << particle_vel[particle_index][2] << "\t";
                    dem_out << particle_omega[particle_index][0] << "\t" << particle_omega[particle_index][1] << "\t" << particle_omega[particle_index][2] << "\t";
                    dem_out << saveRollingTorque[0] << "\t" << saveRollingTorque[1] << "\t" << saveRollingTorque[2];
                    if(particle_index == d_num_of_particles-1) dem_out << "\n\n\n";
                    else dem_out << "\n";
                }
            }
            
        } //dem iterations
        dem_out.close();
        if(std::strcmp(d_simulation_type.c_str(), "dry") == 0)
            TBOX_ERROR("DEM iterations completed. Check dem_out.dat for details." << std::endl);
        
        // update global variables
        for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
        {
            if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;
            for(int d = 0; d < NDIM; ++d)
            {   
                structure_COM[particle_index][d] = particle_pos[particle_index][d];
                structure_vel[particle_index][d] = particle_vel[particle_index][d];
                structure_omega[particle_index][d] = particle_omega[particle_index][d];
            }
        }      
    }

    void
    ForceProjector::cundallDEM(const int total_dem_iterations, int finest_ln)
    {
        // create particle data
        std::vector<IBTK::Vector3d> particle_pos(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> particle_vel(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> particle_omega(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));

        // wall particle data
        std::vector<IBTK::Vector3d> wallParticle_vel(num_wallParticles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> wallParticle_omega(num_wallParticles, IBTK::Vector3d(0.0, 0.0, 0.0));

        for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
        {
            for(int d = 0; d < NDIM; ++d)
            {
                particle_pos[particle_index][d] = structure_COM[particle_index][d];
                particle_vel[particle_index][d] = structure_vel[particle_index][d];
                particle_omega[particle_index][d] = structure_omega[particle_index][d];
            }   
        }

        particle_pos.insert(particle_pos.end(), wallParticle_com.begin(), wallParticle_com.end());
        particle_vel.insert(particle_vel.end(), wallParticle_vel.begin(), wallParticle_vel.end());
        particle_omega.insert(particle_omega.end(), wallParticle_omega.begin(), wallParticle_omega.end());
        //todo: particle_tag and particle_rad are repeatedly formed, can we create them once ?
        particle_tag.insert(particle_tag.end(), wallParticle_tag.begin(), wallParticle_tag.end());
        particle_rad.insert(particle_rad.end(), wallParticle_rad.begin(), wallParticle_rad.end());

        //translational terms
        std::vector<IBTK::Vector3d> rtd2(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rtd3(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rtd4(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        
        //rotational terms
        std::vector<IBTK::Vector3d> rot_rtd2(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rot_rtd3(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));
        std::vector<IBTK::Vector3d> rot_rtd4(d_num_of_particles, IBTK::Vector3d(0.0, 0.0, 0.0));

        std::ofstream dem_out;
        dem_out.open("ParticlesDump/dem_out.dat");
        double dem_time = 0.0;
        
        int num_walls = walls.size();
        std::vector<std::vector<IBTK::Vector3d>> Mrk(
            d_num_of_particles,
            std::vector<IBTK::Vector3d>(
                d_num_of_particles+num_wallParticles+num_walls,
                IBTK::Vector3d(0.0, 0.0, 0.0)
            )
        );
        IBTK::Vector3d theta_roll = IBTK::Vector3d::Zero();                                                                                                                       
        for(int dem_iter = 0; dem_iter < total_dem_iterations; dem_iter++)
        {
            // set particle force to zero and predict pos, vel, omega, rtd2, rtd3
            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                particle_force[particle_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                particle_torque[particle_index] = IBTK::Vector3d(0.0, 0.0, 0.0);

                // prediction
                double a1 = d_dem_dt;
                double a2 = a1 * d_dem_dt / 2.0;
                double a3 = a2 * d_dem_dt / 3.0;
                double a4 = a3 * d_dem_dt / 4.0;

                for(int d = 0; d < 3; d++)
                {
                    if(dem_iter < 1500000 && d == 0) continue;
                    particle_pos[particle_index][d] += a1 * particle_vel[particle_index][d] + a2 * rtd2[particle_index][d] + a3 * rtd3[particle_index][d] + a4 * rtd4[particle_index][d];
                    particle_vel[particle_index][d] += a1 * rtd2[particle_index][d] + a2 * rtd3[particle_index][d]  + a3 * rtd4[particle_index][d];
                    rtd2[particle_index][d] += a1 * rtd3[particle_index][d]  + a2 * rtd4[particle_index][d];
                    rtd3[particle_index][d] += a1 * rtd4[particle_index][d];
                }

                if(dem_iter == 1500000)
                {
                    particle_vel[particle_index] += IBTK::Vector3d(100.0*std::cos(10.0*M_PI/180.0), 100.0*std::sin(10.0*M_PI/180.0), 0.0);
                }

                // rotational
                particle_phi[particle_index] += a1 * particle_omega[particle_index] + a2 * rot_rtd2[particle_index] + a3 * rot_rtd3[particle_index] + a4 * rot_rtd4[particle_index];
                particle_omega[particle_index] += a1 * rot_rtd2[particle_index] + a2 * rot_rtd3[particle_index]  + a3 * rot_rtd4[particle_index];
                rot_rtd2[particle_index] += a1 * rot_rtd3[particle_index]  + a2 * rot_rtd4[particle_index];
                rot_rtd3[particle_index] += a1 * rot_rtd4[particle_index];
            }
            
            // compute forces
            IBTK::Vector3d saveRollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                // particle-particle interaction
                for(int neigh_part_index = particle_index + 1; neigh_part_index < d_num_of_particles + num_wallParticles; neigh_part_index++)
                {
                    if(particle_tag[neigh_part_index] == 0 && !d_lag_data_manager->getLagrangianStructureIsActivated(neigh_part_index,finest_ln)) continue;

                    IBTK::Vector3d d = particle_pos[particle_index] - particle_pos[neigh_part_index];
                    double dist = d.norm();
                    double overlap = particle_rad[particle_index] + particle_rad[neigh_part_index] - dist;
                    IBTK::Vector3d en = d / dist;

                    if(overlap <= 0.0)
                    {
                        Mrk[particle_index][neigh_part_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                        continue; // no overlap, no force
                    }
                    
                    double reff = (particle_rad[particle_index] * particle_rad[neigh_part_index]) /
                                (particle_rad[particle_index] + particle_rad[neigh_part_index]);
                    
                    // relative velocity
                    IBTK::Vector3d vr = particle_vel[particle_index] - particle_vel[neigh_part_index];
                    // normal componet of relative velocity
                    IBTK::Vector3d vn = (vr.dot(en))*en;
                    // tangential component of relative velocity
                    IBTK::Vector3d vt = vr - vn;
                                                    
                    /*------------------------- Normal Force -------------------------*/
                    // elasting part
                    double Eeff = 2.0*((1.0-d_nu*d_nu)/d_Y); // bug: assumes both particles are of same material
                    Eeff = 1.0/Eeff;
                    IBTK::Vector3d fne = 4.0/3.0 * Eeff * std::sqrt(reff) * std::pow(overlap, 1.5) * en;
                    
                    // damping part
                    double contact_radius = std::sqrt(overlap*reff);
                    double knd = 4.0/3 * Eeff * contact_radius;
                    double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                    double mass_neigh = 4.0/3.0 * M_PI * std::pow(particle_rad[neigh_part_index],3) * d_rho_body;
                    double meff = mass * mass_neigh / (mass + mass_neigh);

                    d_gamma = -2.0 * std::sqrt(5.0/6) * std::log(d_coeff_rest)/std::sqrt(M_PI*M_PI + std::log(d_coeff_rest)*std::log(d_coeff_rest)) * std::sqrt(3.0/2 * knd * meff);
                    IBTK::Vector3d fndamp = -d_gamma * vn;

                    IBTK::Vector3d fn = fne + fndamp;
                    /*------------------------- Normal Force -------------------------*/


                    /*------------------------ Tangential Force ----------------------*/                
                    // rotational contribution
                    IBTK::Vector3d wr = particle_rad[particle_index] * particle_omega[particle_index] +
                                        particle_rad[neigh_part_index] * particle_omega[neigh_part_index];
                
                    IBTK::Vector3d vtrel = vt - wr.cross(en);
                
                    IBTK::Vector3d et = IBTK::Vector3d::Zero();
                    if (vtrel.norm() > 1.0e-12) et = vtrel.normalized();

                    IBTK::Vector3d ft = -d_gamma * vtrel; //assumption: gamma_n = gamma_t
                
                    // Coulumb's friction limit
                    ft = -1.0 * std::min(d_friction_coeff * fn.norm(), ft.norm()) * et;
                    /*------------------------ Tangential Force ----------------------*/
                    

                    /*-------------------- Total force & torque (before rolling) -------------------*/
                    IBTK::Vector3d f_total = fn + ft;
                    particle_force[particle_index] += f_total;
                
                    IBTK::Vector3d radVec = -1.0 * (particle_rad[particle_index] - 0.5*overlap) * en; // radius pointing from center to contact point
                    particle_torque[particle_index] += radVec.cross(ft);
                    /*-------------------- Total force & torque (before rolling) -------------------*/


                    /*-------------------- Rolling ----------------------------------------*/
                    IBTK::Vector3d rollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
                    if(std::strcmp(d_rolling_friction_model.c_str(), "Luding") == 0)
                    {
                        IBTK::Vector3d vroll = -reff * (particle_omega[particle_index] - particle_omega[neigh_part_index]).cross(en);
                        IBTK::Vector3d displacement_roll = vroll * d_dem_dt;
                        IBTK::Vector3d Froll = d_kroll * displacement_roll - d_gamma_roll * vroll;

                        // Coulomb's friction limit for rolling
                        IBTK::Vector vroll_dir = IBTK::Vector3d::Zero();
                        if (vroll.norm() > 1.0e-12) vroll_dir = vroll.normalized(); 
                        Froll = std::min(d_rolling_friction * fn.norm(), Froll.norm()) * vroll_dir;
                        
                        rollingTorque = (particle_rad[particle_index]*en).cross(Froll);
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else if(std::strcmp(d_rolling_friction_model.c_str(), "EPSD") == 0)
                    {
                        theta_roll = (particle_omega[particle_index] - particle_omega[neigh_part_index]) * d_dem_dt;
                        // spring torque
                        bool full_mobilization = false;
                        double kr = 2.25 * knd * d_rolling_friction * d_rolling_friction  * reff * reff;
                        Mrk[particle_index][neigh_part_index] += -1.0 * kr * theta_roll;
                        if((Mrk[particle_index][neigh_part_index]).norm() > d_rolling_friction * reff * fn.norm())
                        {
                            full_mobilization = true;
                            Mrk[particle_index][neigh_part_index] = -1.0 * d_rolling_friction * reff * fn.norm() * theta_roll.normalized();
                        }
                        
                        // viscous damping torque
                        double I1 = 1.0/2.0 * mass * particle_rad[particle_index] * particle_rad[particle_index];
                        double I2 = 1.0/2.0 * mass_neigh * particle_rad[neigh_part_index] * particle_rad[neigh_part_index];
                        double Ir = 1.0/(I1 + mass * particle_rad[particle_index] * particle_rad[particle_index]);
                        Ir += 1.0/(I2 + mass_neigh * particle_rad[neigh_part_index] * particle_rad[neigh_part_index]);
                        Ir = 1.0/Ir;
                        double Cr_crit = 2.0 * std::sqrt(Ir * kr);
                        double Cr = 0.3 * Cr_crit;
                        IBTK::Vector3d Mrd = -1.0 * 0.0 * Cr * (particle_omega[particle_index]); // 0.0 is intentionally kept
                        if(!full_mobilization)
                            Mrd = -1.0 * Cr * (particle_omega[particle_index] - particle_omega[neigh_part_index]);
                        
                        rollingTorque = Mrk[particle_index][neigh_part_index] + Mrd;
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else // none
                    { 
                        rollingTorque = IBTK::Vector3d::Zero();
                    }
                    /*-------------------- Rolling ------------------------------------------*/

                    /*--------------------- Accounting neighboring particle --------------------------*/
                    if(particle_tag[neigh_part_index] == 0 && d_lag_data_manager->getLagrangianStructureIsActivated(neigh_part_index,finest_ln)) // 0 means particle, 1,2,3 means wall particles
                    {
                        particle_force[neigh_part_index] -= f_total;
                        radVec = (particle_rad[neigh_part_index] - 0.5*overlap) * en; // for neighbouring particle en is already pointing from center to contact point
                        particle_torque[neigh_part_index] -= radVec.cross(ft);
                        particle_torque[neigh_part_index] -= rollingTorque;
                    }
                    /*--------------------- Accounting neighboring particle --------------------------*/

                } // neighbouring particle loop
                
                
                // wall-particle interaction
                int dem_entity_index = d_num_of_particles + num_wallParticles;
                for(const Wall& wall : walls)
                {
                    IBTK::Vector3d P1 = wall.corners[0], P2 = wall.corners[1], P3 = wall.corners[2], P4 = wall.corners[3];
                    // this computation is intentionally kept here
                    double A = (P2[1] - P1[1]) * (P3[2] - P1[2]) - (P2[2] - P1[2]) * (P3[1] - P1[1]);
                    double B = (P2[2] - P1[2]) * (P3[0] - P1[0]) - (P2[0] - P1[0]) * (P3[2] - P1[2]);
                    double C = (P2[0] - P1[0]) * (P3[1] - P1[1]) - (P2[1] - P1[1]) * (P3[0] - P1[0]);
                    double D = -(A * P1[0] + B * P1[1] + C * P1[2]);
                    double planeValueAtParticleCenter = A * particle_pos[particle_index][0] + B * particle_pos[particle_index][1] + C * particle_pos[particle_index][2] + D; //Value of the plane at paticle_pos
                    double dist = std::abs(planeValueAtParticleCenter) / std::sqrt(A*A + B*B + C*C);
                    double overlap = particle_rad[particle_index] - dist;
                    
                    if(overlap <= 0.0)
                    {
                        Mrk[particle_index][dem_entity_index] = IBTK::Vector3d(0.0, 0.0, 0.0);
                        dem_entity_index++;
                        continue; // no overlap, no force
                    }
                    bool lessThanX = (particle_pos[particle_index][0] + particle_rad[particle_index]) < std::min({P1[0], P2[0], P3[0], P4[0]}) ? true : false;
                    bool moreThanX = (particle_pos[particle_index][0] - particle_rad[particle_index]) > std::max({P1[0], P2[0], P3[0], P4[0]}) ? true : false;
                    bool lessThanY = (particle_pos[particle_index][1] + particle_rad[particle_index]) < std::min({P1[1], P2[1], P3[1], P4[1]}) ? true : false;
                    bool moreThanY = (particle_pos[particle_index][1] - particle_rad[particle_index]) > std::max({P1[1], P2[1], P3[1], P4[1]}) ? true : false;
                    bool lessThanZ = (particle_pos[particle_index][2] + particle_rad[particle_index]) < std::min({P1[2], P2[2], P3[2], P4[2]}) ? true : false;
                    bool moreThanZ = (particle_pos[particle_index][2] - particle_rad[particle_index]) > std::max({P1[2], P2[2], P3[2], P4[2]}) ? true : false;

                    if(lessThanX || moreThanX || lessThanY || moreThanY || lessThanZ || moreThanZ) continue; // no interaction possible
                    
                    double reff = particle_rad[particle_index];
                    IBTK::Vector3d wallNormal = IBTK::Vector3d(A, B, C).normalized();
                    IBTK::Vector3d en = wallNormal * (planeValueAtParticleCenter/std::abs(planeValueAtParticleCenter));

                    // relative velocity
                    IBTK::Vector3d vr = particle_vel[particle_index];
                    // normal component of relative velocity
                    IBTK::Vector3d vn = (vr.dot(en))*en;
                    // tangential component of relative velocity
                    IBTK::Vector3d vt = vr - vn;
                                                    
                    /*------------------------- Normal Force -------------------------*/
                    // elasting part
                    double Eeff = 2.0*((1.0-d_nu*d_nu)/d_Y); // bug: assumes particle and wall are of same material
                    Eeff = 1.0/Eeff;
                    IBTK::Vector3d fne = 4.0/3.0 * Eeff * std::sqrt(reff) * std::pow(overlap, 1.5) * en;
                    
                    // damping part
                    double contact_radius = std::sqrt(overlap*reff);
                    double knd = 4.0/3 * Eeff * contact_radius;
                    double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                    double meff = mass;

                    d_gamma = -2.0 * std::sqrt(5.0/6) * std::log(d_coeff_rest)/std::sqrt(M_PI*M_PI + std::log(d_coeff_rest)*std::log(d_coeff_rest)) * std::sqrt(3.0/2 * knd * meff);
                    IBTK::Vector3d fndamp = -d_gamma * vn;

                    IBTK::Vector3d fn = fne + fndamp;
                    /*------------------------- Normal Force -------------------------*/


                    /*------------------------ Tangential Force ----------------------*/              
                    // rotational contribution
                    IBTK::Vector3d wr = particle_rad[particle_index] * particle_omega[particle_index];
                
                    IBTK::Vector3d vtrel = vt - wr.cross(en);
                
                    IBTK::Vector3d et = IBTK::Vector3d::Zero();
                    if (vtrel.norm() > 1.0e-12) et = vtrel.normalized();

                    IBTK::Vector3d ft = -d_gamma * vtrel; //assumption: gamma_n = gamma_t
                
                    // Coulumb's friction limit
                    ft = -1.0 * std::min(d_friction_coeff * fn.norm(), ft.norm()) * et;
                    /*------------------------ Tangential Force ----------------------*/
                    

                    /*-------------------- Total force & torque (before rolling) -------------------*/
                    IBTK::Vector3d f_total = fn + ft;
                    particle_force[particle_index] += f_total;

                
                    IBTK::Vector3d radVec = -1.0 * (particle_rad[particle_index] - 0.5*overlap) * en; // radius pointing from center to contact point
                    particle_torque[particle_index] += radVec.cross(ft);
                    /*-------------------- Total force & torque (before rolling) -------------------*/


                    /*-------------------- Rolling ----------------------------------------*/
                    IBTK::Vector3d rollingTorque = IBTK::Vector3d(0.0, 0.0, 0.0);
                    if(std::strcmp(d_rolling_friction_model.c_str(), "Luding") == 0)
                    {
                        IBTK::Vector3d vroll = -reff * (particle_omega[particle_index]).cross(en);
                        IBTK::Vector3d displacement_roll = vroll * d_dem_dt;
                        IBTK::Vector3d Froll = d_kroll * displacement_roll - d_gamma_roll * vroll;

                        // Coulomb's friction limit for rolling
                        IBTK::Vector vroll_dir = IBTK::Vector3d::Zero();
                        if (vroll.norm() > 1.0e-12) vroll_dir = vroll.normalized(); 
                        Froll = std::min(d_rolling_friction * fn.norm(), Froll.norm()) * vroll_dir;
                        
                        rollingTorque = (particle_rad[particle_index]*en).cross(Froll);
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else if(std::strcmp(d_rolling_friction_model.c_str(), "EPSD") == 0)
                    {
                        theta_roll = (particle_omega[particle_index]) * d_dem_dt;
                        // spring torque
                        bool full_mobilization = false;
                        double kr = 2.25 * knd * d_rolling_friction * d_rolling_friction  * reff * reff;
                        Mrk[particle_index][dem_entity_index] += -1.0 * kr * theta_roll;
                        if((Mrk[particle_index][dem_entity_index]).norm() > d_rolling_friction * reff * fn.norm())
                        {
                            full_mobilization = true;
                            Mrk[particle_index][dem_entity_index] = -1.0 * d_rolling_friction * reff * fn.norm() * (theta_roll.normalized());
                        }
                        
                        // viscous damping torque
                        double I1 = 1.0/2.0 * mass * particle_rad[particle_index] * particle_rad[particle_index];
                        double Ir = 1.0/(I1 + mass * particle_rad[particle_index] * particle_rad[particle_index]);
                        Ir = 1.0/Ir;
                        double Cr_crit = 2.0 * std::sqrt(Ir * kr);
                        double Cr = 0.3 * Cr_crit;
                        IBTK::Vector3d Mrd = -1.0 * 0.0 * Cr * (particle_omega[particle_index]); // 0.0 is intentionally kept
                        if(!full_mobilization)
                            Mrd = -1.0 * Cr * (particle_omega[particle_index]);
                        
                        rollingTorque = Mrk[particle_index][dem_entity_index] + Mrd;
                        particle_torque[particle_index] += rollingTorque;
                    }
                    else // none
                    { 
                        rollingTorque = IBTK::Vector3d::Zero();
                    }
                    /*-------------------- Rolling ------------------------------------------*/
                    saveRollingTorque = rollingTorque; 
                    dem_entity_index ++;
                } // walls

            } // particle loop

            // correct
            IBTK::Vector3d corr;
            IBTK::Vector3d new_lin_acc;
            IBTK::Vector3d new_rot_acc;
            IBTK::Vector3d gravity = IBTK::Vector3d(d_grav_const[0], d_grav_const[1], d_grav_const[2]);
            double dtrez = 1.0 / d_dem_dt;
            const double coeff0 = (19.0/90.0) * (d_dem_dt * d_dem_dt / 2.0);
            const double coeff1 = (3.0/4.0) * (d_dem_dt / 2.0);
            const double coeff3 = (1.0/2.0) * (3.0 * dtrez);
            const double coeff4 = (1.0/12.0) * (12.0 * (dtrez * dtrez));

            for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
            {
                if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;

                double mass = 4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3) * d_rho_body;
                double moment_of_inertia = 1.0/2.0 * mass * std::pow(particle_rad[particle_index],2);

                new_lin_acc = 1.0/mass * (particle_force[particle_index] + (d_rho_body-d_rho_fluid)*4.0/3.0 * M_PI * std::pow(particle_rad[particle_index],3)* gravity);
                new_rot_acc = 1.0/moment_of_inertia * particle_torque[particle_index];

                corr = new_lin_acc - rtd2[particle_index];
                particle_pos[particle_index] += coeff0 * corr;
                particle_vel[particle_index] += coeff1 * corr;
                rtd2[particle_index] = new_lin_acc;
                rtd3[particle_index] += coeff3 * corr;
                rtd4[particle_index] += coeff4 * corr;

                corr = new_rot_acc - rot_rtd2[particle_index];
                particle_phi[particle_index] += coeff0 * corr;
                particle_omega[particle_index] += coeff1 * corr;
                rot_rtd2[particle_index] = new_rot_acc;
                rot_rtd3[particle_index] += coeff3 * corr;
                rot_rtd4[particle_index] += coeff4 * corr;
            }    // particle loop

            dem_time += d_dem_dt;
            // write to file
            if(std::strcmp(d_simulation_type.c_str(), "dry")==0 && (dem_iter % d_dem_print == 0 /*|| (dem_iter+1) % d_dem_print == 0*/))
            {
                std::cout << dem_iter << std::endl;
                dem_out << dem_time << "\n";
                for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
                {
                    dem_out << particle_index << "\t" << particle_pos[particle_index][0] << "\t" << particle_pos[particle_index][1] << "\t" << particle_pos[particle_index][2] << "\t";
                    dem_out << particle_vel[particle_index][0] << "\t" << particle_vel[particle_index][1] << "\t" << particle_vel[particle_index][2] << "\t";
                    dem_out << particle_omega[particle_index][0] << "\t" << particle_omega[particle_index][1] << "\t" << particle_omega[particle_index][2] << "\t";
                    dem_out << saveRollingTorque[0] << "\t" << saveRollingTorque[1] << "\t" << saveRollingTorque[2];
                    if(particle_index == d_num_of_particles-1) dem_out << "\n\n\n";
                    else dem_out << "\n";
                }
            }
            
        } //dem iterations
        dem_out.close();
        if(std::strcmp(d_simulation_type.c_str(), "dry") == 0)
            TBOX_ERROR("DEM iterations completed. Check dem_out.dat for details." << std::endl);
        
        // update global variables
        for(int particle_index = 0; particle_index < d_num_of_particles; particle_index++)
        {
            if(!d_lag_data_manager->getLagrangianStructureIsActivated(particle_index,finest_ln)) continue;
            for(int d = 0; d < NDIM; ++d)
            {   
                structure_COM[particle_index][d] = particle_pos[particle_index][d];
                structure_vel[particle_index][d] = particle_vel[particle_index][d];
                structure_omega[particle_index][d] = particle_omega[particle_index][d];
            }
        }      
    }
} // namespace IBTK
