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

// Config files
#include <SAMRAI_config.h>

// Headers for basic PETSc functions
#include <petscsys.h>

// Headers for basic SAMRAI objects
#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

// Headers for application-specific algorithm/data structure objects
#include <ConstraintIBMethod.h>
#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBStandardForceGen.h>
#include <ibamr/IBStandardInitializer.h>
#include <ibamr/INSCollocatedHierarchyIntegrator.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/LData.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <ibamr/app_namespaces.h>

// Application
#include "CartGridBodyForce.h"
#include "ForceProjector.h"
#include "RigidBodyKinematics.h"

int max_finest_ln;
std::vector<double> xcom;
std::vector<double> ycom;
std::vector<double> zcom;
std::vector<double> rp_sum = {0.0};

double Lx, Nx, DXFINEST;
double DIAMETER;
int num_structures;
int num_static_structures;
std::string structureFile;

// Function prototypes
void output_data(Pointer<PatchHierarchy<NDIM> > patch_hierarchy,
                 Pointer<INSHierarchyIntegrator> navier_stokes_integrator,
                 LDataManager* l_data_manager,
                 const int iteration_num,
                 const double loop_time,
                 const string& data_dump_dirname);

void
generate_structure( const unsigned int& strct_num,
                     const int& ln,
                     int& num_vertices,
                     std::vector<IBTK::Point>& vertex_posn,
                     void* /*ctx*/)
{
    double dx = DXFINEST;
    int NX = ceil(2.0*DIAMETER / dx);
    if ( strct_num == static_cast<const unsigned int>(num_structures - num_static_structures)){
        int vertex_id = 0; 
       std::ifstream structureData;
       structureData.open(structureFile);
       structureData >> num_vertices;
       vertex_posn.resize(num_vertices);
       for (int i = 1; i<=num_vertices; i++){
        IBTK::Point& X = vertex_posn[vertex_id];
        structureData >> X(0);
        structureData >> X(1);
        structureData >> X(2);
        vertex_id++;
       }
       structureData.close();
    }
    else{
        num_vertices = 0;
        std::vector<std::vector<double> > sphere_coords(NDIM);
        const double X_cm = xcom[strct_num];
        const double Y_cm = ycom[strct_num];
        const double Z_cm = zcom[strct_num];
        for (int k = 0; k < NX; ++k)
        {
            const double Z = Z_cm - 0.5 * DIAMETER + k * dx;
            for (int i = 0; i < NX; ++i)
            {
                const double X = X_cm - 0.5 * DIAMETER + i * dx;
                for (int j = 0; j < NX; ++j)
                {
                    const double Y = Y_cm - 0.5 * DIAMETER + j * dx;
                    double dist = std::sqrt((X - X_cm) * (X - X_cm) + (Y - Y_cm) * (Y - Y_cm) + (Z - Z_cm) * (Z - Z_cm));
                    if (dist < 0.5 * DIAMETER)
                    {
                        sphere_coords[0].push_back(X);
                        sphere_coords[1].push_back(Y);
                        sphere_coords[2].push_back(Z);
                        rp_sum[strct_num] += dist;
                        num_vertices ++;
                    }
                }
            }
        }
        vertex_posn.resize(num_vertices);
        for (int k = 0; k < num_vertices; ++k)
        {
            IBTK::Point& X = vertex_posn[k];
            X(0) = sphere_coords[0][k];
            X(1) = sphere_coords[1][k];
            X(2) = sphere_coords[2][k];
        }
    } 
  
    return;
} // generate_structure

/*******************************************************************************
 * For each run, the input filename and restart information (if needed) must   *
 * be given on the command line.  For non-restarted case, command line is:     *
 *                                                                             *
 *    executable <input file name>                                             *
 *                                                                             *
 * For restarted run, command line is:                                         *
 *                                                                             *
 *    executable <input file name> <restart directory> <restart number>        *
 *                                                                             *
 *******************************************************************************/
int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    { // cleanup dynamically allocated objects prior to shutdown

        // Parse command line options, set some standard options from the input
        // file, initialize the restart database (if this is a restarted run),
        // and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        // Get various standard options set in the input file.
        const bool dump_viz_data = app_initializer->dumpVizData();
        const int viz_dump_interval = app_initializer->getVizDumpInterval();
        const bool uses_visit = dump_viz_data && !app_initializer->getVisItDataWriter().isNull();

        const bool dump_restart_data = app_initializer->dumpRestartData();
        const int restart_dump_interval = app_initializer->getRestartDumpInterval();
        const string restart_dump_dirname = app_initializer->getRestartDumpDirectory();

        const bool dump_postproc_data = app_initializer->dumpPostProcessingData();
        const int postproc_data_dump_interval = app_initializer->getPostProcessingDataDumpInterval();
        const string postproc_data_dump_dirname = app_initializer->getPostProcessingDataDumpDirectory();
        if (dump_postproc_data && (postproc_data_dump_interval > 0) && !postproc_data_dump_dirname.empty())
        {
            Utilities::recursiveMkdir(postproc_data_dump_dirname);
        }

        const bool dump_timer_data = app_initializer->dumpTimerData();
        const int timer_dump_interval = app_initializer->getTimerDumpInterval();

        // Create major algorithm and data objects that comprise the
        // application.  These objects are configured from the input database
        // and, if this is a restarted run, from the restart database.
        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));

        num_structures = input_db->getIntegerWithDefault("num_structures", 1);
        Pointer<ConstraintIBMethod> ib_method_ops = new ConstraintIBMethod(
            "ConstraintIBMethod", app_initializer->getComponentDatabase("ConstraintIBMethod"), num_structures);
        Pointer<IBHierarchyIntegrator> time_integrator =
            new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator",
                                              app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                              ib_method_ops,
                                              navier_stokes_integrator);

        Pointer<CartesianGridGeometry<NDIM> > grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM> > patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);

        Pointer<StandardTagAndInitialize<NDIM> > error_detector =
            new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize",
                                               time_integrator,
                                               app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM> > box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM> > load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM> > gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);
        
        //read some parameters that help in structure generations
        Lx = input_db->getDouble("Lx");
        Nx = input_db->getInteger("Nx");
        DXFINEST = input_db->getDouble("DX_FINEST");
        double particle_rad = input_db -> getDouble("particle_radius");
        DIAMETER = 2.0 * particle_rad;

        // Configure the IB solver.
        Pointer<IBRedundantInitializer> ib_initializer = new IBRedundantInitializer(
            "IBRedundantInitializer", app_initializer->getComponentDatabase("IBRedundantInitializer"));
        
        num_static_structures = input_db->getIntegerWithDefault("static_structures", 0);
        int num_particles = num_structures - num_static_structures;
        tbox::Array<std::string> structure_names(num_structures);
        // particles' name
        for(int i = 0; i < num_particles; i++)
            structure_names[i] = "p_" + std::to_string(i);

        // static structures' name (taken from input)
        tbox::Array<std::string> static_structure_names = app_initializer->getComponentDatabase("ConstraintIBKinematics")->getStringArray("structure_names");
        for(int i = 0; i < num_static_structures; i++)
        {
            structure_names[num_particles + i] = static_structure_names[i];
        }

        //read COM of all structures at once
        double XCOM, YCOM, ZCOM, radius;
        int tag;
        std::vector<double> particles_radii;
        std::vector<int> particles_tag;
        rp_sum.resize(num_particles);
        std::vector<std::string> struct_list_vec;
        std::string particleFile = input_db->getString("particleFile");
        std::ifstream strctFile(particleFile);
        for(int i = 0; i < num_particles; ++i){
            struct_list_vec.push_back(structure_names[i]);
            strctFile >> XCOM >> YCOM >> ZCOM >> radius >> tag;
            xcom.push_back(XCOM);
            ycom.push_back(YCOM);
            zcom.push_back(ZCOM);
            particles_radii.push_back(radius);
            particles_tag.push_back(tag);
        }
        strctFile.close();

        if(num_static_structures)
        {
            structureFile = input_db->getString("structureFile");    
	        struct_list_vec.push_back(structure_names[num_particles]); //assumption: last structure is assumed to be static structure
        }
        
        max_finest_ln = input_db->getInteger("MAX_LEVELS") - 1;
        ib_initializer->setStructureNamesOnLevel(max_finest_ln, struct_list_vec); //takes structure names
	    ib_initializer->registerInitStructureFunction(generate_structure);
        ib_method_ops->registerLInitStrategy(ib_initializer);
        Pointer<IBStandardForceGen> ib_force_fcn = new IBStandardForceGen();
        ib_method_ops->registerIBLagrangianForceFunction(ib_force_fcn);

        // Create Eulerian initial condition specification objects.
        if (input_db->keyExists("VelocityInitialConditions"))
        {
            Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
                "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerVelocityInitialConditions(u_init);
        }

        if (input_db->keyExists("PressureInitialConditions"))
        {
            Pointer<CartGridFunction> p_init = new muParserCartGridFunction(
                "p_init", app_initializer->getComponentDatabase("PressureInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerPressureInitialConditions(p_init);
        }

        // Create Eulerian boundary condition specification objects (when necessary).
        const IntVector<NDIM>& periodic_shift = grid_geometry->getPeriodicShift();
        vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM);
        if (periodic_shift.min() > 0)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                u_bc_coefs[d] = NULL;
            }
        }
        else
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const std::string bc_coefs_name = "u_bc_coefs_" + std::to_string(d);

                const std::string bc_coefs_db_name = "VelocityBcCoefs_" + std::to_string(d);

                u_bc_coefs[d] = new muParserRobinBcCoefs(
                    bc_coefs_name, app_initializer->getComponentDatabase(bc_coefs_db_name), grid_geometry);
            }
            navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);
        }

        // Create Eulerian body force function specification objects.
        if (input_db->keyExists("ForcingFunction"))
        {
            Pointer<CartGridFunction> f_fcn = new muParserCartGridFunction(
                "f_fcn", app_initializer->getComponentDatabase("ForcingFunction"), grid_geometry);
            time_integrator->registerBodyForceFunction(f_fcn);
        }
        
        /*----------------------------- initialize force projector object ----------------------------------------*/
        ForceProjector* ptr_force =
            new IBTK::ForceProjector("ForceProjector",
                                     ib_method_ops->getLDataManager(),
                                     patch_hierarchy,
                                     app_initializer->getComponentDatabase("ForceProjector"),
                                     ib_method_ops,
                                     "STAGGERED");
        ib_method_ops->registerPreProcessSolveFluidEquationsCallBackFunction(&callForceProjectorCallBackFunction,
                                                                             static_cast<void*>(ptr_force));
        
        bool restarted = false;
        if(argc > 2) restarted = true;                                                                   
        ptr_force->setForceProjectorParameters(rp_sum, num_particles, restarted);
        /*----------------------------- initialize force projector object. ----------------------------------------*/
        
        /*------------------------------------ create particles database --------------------------------------------*/
        Pointer<Database> structure_db = new tbox::MemoryDatabase("particles_db");
        for (int i = 0; i < num_particles; ++i)
        {
            Pointer<Database> particle_i_db = structure_db->putDatabase("p_" + std::to_string(i));
            tbox::Array<int> calculate_translational_momentum(3);
            tbox::Array<int> calculate_rotational_momentum(3);
            tbox::Array<int> tagged_pt_identifier(2);
            for(int d = 0; d < 3; ++d)
            {
                calculate_translational_momentum[d] = 1;
                calculate_rotational_momentum[d] = 1;
            }
            tagged_pt_identifier[0] = max_finest_ln;
            tagged_pt_identifier[1] = 0;
            particle_i_db->putString("structure_names", structure_names[i]);
            particle_i_db->putInteger("structure_levels", max_finest_ln);
            particle_i_db->putIntegerArray("calculate_translational_momentum", calculate_translational_momentum);
            particle_i_db->putIntegerArray("calculate_rotational_momentum", calculate_translational_momentum);
            particle_i_db->putString("lag_position_update_method", "CONSTRAINT_VELOCITY");
            particle_i_db->putIntegerArray("tagged_pt_identifier", tagged_pt_identifier);

            particle_i_db->putString("kinematics_velocity_function_0", "0.0");
            particle_i_db->putString("kinematics_velocity_function_1", "0.0");
            particle_i_db->putString("kinematics_velocity_function_2", "0.0");
        }
        /*------------------------------------ create particles database --------------------------------------------*/

        /*------------------------------------------ read & register wall particles (if any) --------------------------------------------------*/
        int num_wallParticles = 0;
        double com_x, com_y, com_z, rad;
        int type;
        std::vector<double> wallParticle_rad;
        std::vector<IBTK::Vector3d> wallParticle_com;
        std::vector<int> wallParticle_tag;
        
        if(input_db->keyExists("wallParticlesFile"))
        {
            std::string wallParticleFile = input_db->getString("wallParticlesFile");

            std::ifstream wallParticledata;
            wallParticledata.open(wallParticleFile);
            while(wallParticledata >> com_x >> com_y >> com_z >> rad >> type){
                wallParticle_com.push_back(IBTK::Vector3d(com_x, com_y, com_z));
                wallParticle_rad.push_back(rad);
                wallParticle_tag.push_back(type);
                num_wallParticles++;
            }
            wallParticledata.close();
        }
        ptr_force->setParticlesInfo(num_wallParticles, wallParticle_com, wallParticle_rad, wallParticle_tag, particles_radii, particles_tag);
        /*------------------------------------------ read & register wall particles (if any) --------------------------------------------------*/

        /*----------------- read and register walls (applies to both domain walls and internal walls) -------------------------------*/
        std::vector<Wall> walls;
        tbox::Array<std::string> wall_names = app_initializer->getComponentDatabase("Walls")->getStringArray("wall_names");
        for(int i=0; i < wall_names.size(); i++)
        {
            Pointer<Database> wall_i = app_initializer->getComponentDatabase("Walls")->getDatabase(wall_names[i]);
            SAMRAI::tbox::Array<double> C1, C2, C3, C4;
            C1 = wall_i->getDoubleArray("C1");
            C2 = wall_i->getDoubleArray("C2");
            C3 = wall_i->getDoubleArray("C3");
            C4 = wall_i->getDoubleArray("C4");
            walls.push_back(Wall({IBTK::Vector3d( C1[0],C1[1],C1[2]),
                                  IBTK::Vector3d( C2[0],C2[1],C2[2]), 
                                  IBTK::Vector3d( C3[0],C3[1],C3[2]), 
                                  IBTK::Vector3d( C4[0],C4[1],C4[2])}, wall_names[i]));
        }
        ptr_force->registerWalls(walls);
        /*----------------- read and register walls (applies to both domain walls and internal walls) -------------------------------*/


        // initialize Eulerian body force object.
        Pointer<CartGridFunction> ptr_cartgravityforce =
            new IBTK::CartGridBodyForce(ptr_force->getEulerianForcePatchDataIndex());
        time_integrator->registerBodyForceFunction(ptr_cartgravityforce);

        // Set up visualization plot file writers.
        Pointer<VisItDataWriter<NDIM> > visit_data_writer = app_initializer->getVisItDataWriter();
        Pointer<LSiloDataWriter> silo_data_writer = app_initializer->getLSiloDataWriter();
        if (uses_visit)
        {
            ib_initializer->registerLSiloDataWriter(silo_data_writer);
            ib_method_ops->registerLSiloDataWriter(silo_data_writer);
            time_integrator->registerVisItDataWriter(visit_data_writer);
        }

        // Initialize hierarchy configuration and data on all patches.
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        
        

        // Create ConstraintIBKinematics objects
        vector<Pointer<ConstraintIBKinematics> > ibkinematics_ops_vec;
        for (int i = 0; i < structure_names.size(); ++i)
        {
            Pointer<RigidBodyKinematics> ib_kinematics_op;
            Pointer<Database> struct_db;
            if(i < num_particles)
                struct_db = structure_db->getDatabase(structure_names[i]);
            else
                struct_db = app_initializer->getComponentDatabase("ConstraintIBKinematics")->getDatabase(structure_names[i]);
            ib_kinematics_op = new RigidBodyKinematics(
                structure_names[i],
                struct_db,
                ib_method_ops->getLDataManager(),
                patch_hierarchy);
            ibkinematics_ops_vec.push_back(ib_kinematics_op);
        }
        // register ConstraintIBKinematics objects with ConstraintIBMethod.
        ib_method_ops->registerConstraintIBKinematics(ibkinematics_ops_vec);
        ib_method_ops->initializeHierarchyOperatorsandData();

        // associate volume element with force projector.
        ptr_force->associateVolumeElement(ib_method_ops->getVolumeElement()[0]);

        // Deallocate initialization objects.
        ib_method_ops->freeLInitStrategy();
        ib_initializer.setNull();
        app_initializer.setNull();

        // Print the input database contents to the log file.
        plog << "Input database:\n";
        input_db->printClassData(plog);

        // Write out initial visualization data.
        int iteration_num = time_integrator->getIntegratorStep();
        double loop_time = time_integrator->getIntegratorTime();
        if (dump_viz_data && uses_visit)
        {
            pout << "\n\nWriting visualization files...\n\n";
            time_integrator->setupPlotData();
            visit_data_writer->writePlotData(patch_hierarchy, iteration_num, loop_time);
            silo_data_writer->writePlotData(iteration_num, loop_time);
        }

        /*---------------------------- initial activation and deactivation -----------------------------*/
        const int finest_ln = patch_hierarchy->getFinestLevelNumber();
        int batch = input_db->getIntegerWithDefault("batch", 1);
        int initiallyActiveParticles = input_db->getIntegerWithDefault("initiallyActiveParticles", 0);
        double frequency;
        double phi = input_db-> getDouble("phi"); 
        double Vf = input_db-> getDouble("Vf");
        double Ly_actual = input_db-> getDouble("Ly_actual");
        double Lz = input_db-> getDouble("Lz");
        // assumption: monodisperse particles
        frequency = 100.0 * (4.0/3 * M_PI * std::pow(particle_rad,3)) / (Ly_actual * Lz * Vf * phi); //do "total_simulation_time/f" to calculate total number of particles required
        
        std::vector<int> activeParticles;
        std::vector<int> deactivatedParticles;
        std::cout << "initially active structures" << "\t";
        if(argc > 2){ // if started from restart, read active particles from file
            std::string fileToRead = restart_dump_dirname + "/activeParticles" + argv[argc - 1] + ".dat";
            std::ifstream activeParticlesFile(fileToRead);
            int num;
            while(activeParticlesFile >> num)
            {
                activeParticles.push_back(num);
                std::cout << num << "\t";
                if (activeParticlesFile.peek() == '\n') break;
            }
            std::cout << "\n Deactivated particles" << "\t";
            while(activeParticlesFile >> num)
            {
                deactivatedParticles.push_back(num);
                std::cout << num << "\t";
                if (activeParticlesFile.peek() == '\n') break; //don't read any other lines (if any)
            }
            activeParticlesFile.close();
        }
        else{ // if started from scratch, activate first 'batch' of particles
            for(int i = 0; i < (initiallyActiveParticles + batch); ++i)
            {
                activeParticles.push_back(i);
                std::cout << i << "\t";
            }
        }

        std::cout << std::endl << "initially inactive structures" << "\t";
        std::vector<int> initially_inactive_structures;
        for(int i = 0; i < num_particles; i++){
            // skip inactivating the particles that are in activeParticles vector
            if(std::find(activeParticles.begin(), activeParticles.end(), i) == activeParticles.end()){
                initially_inactive_structures.push_back(i);
                std::cout << i << "\t";
            }
        }
        std::cout << std::endl;

        ib_method_ops->getLDataManager()->inactivateLagrangianStructures(initially_inactive_structures, finest_ln);
        int row = static_cast<int> (activeParticles.size());
        /*---------------------------- initial activation and deactivation -----------------------------*/

        // Main time step loop.
        double loop_time_end = time_integrator->getEndTime();
        double dt = 0.0;
        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            iteration_num = time_integrator->getIntegratorStep();
            loop_time = time_integrator->getIntegratorTime();
            ptr_force->sendIterationNum(iteration_num);

            pout << "\n";
            pout << "+++++++++++++++++++++++++++++++++++++++++++++++++++\n";
            pout << "At beginning of timestep # " << iteration_num << "\n";
            pout << "Simulation time is " << loop_time << "\n";
            pout << "Number of active Structures " << activeParticles.size()  << "\n";

            dt = time_integrator->getMaximumTimeStepSize();
            ptr_force->sendTimeStepSize(dt);
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;

            /**************************************************Activation******************************************************/
            std::vector<std::vector<double>> particle_COM = ib_method_ops->getCurrentStructureCOM();
            // Activation of particles at the inlet
            if(loop_time > (frequency*(row-initiallyActiveParticles)) && loop_time < (frequency*(row-initiallyActiveParticles) + dt) && (activeParticles.size()+1) < static_cast<long unsigned int> (num_structures))
            {
                for(int activateIndex = 1; activateIndex <= batch; ++activateIndex)
                {
                    std::vector<int> activateThese;
                    // non-random activation. To introduce randomness generate particles randomly (in comFile.dat)
                    for(int particle_idx = 0; particle_idx < num_particles; particle_idx++){
                        bool isOverlapping = false;
                        bool isDeactivated = false;

                        //see if particle is deactivated because it has moved out of the domain
                        for(size_t i = 0; i < deactivatedParticles.size(); i++)
                        {
                            if(deactivatedParticles[i] == particle_idx){
                                isDeactivated = true;
                                break;
                            }
                        }

                        //if particle is not activated already and also hasn't passed out of the domain, then only consider it for activation (else), otherwise skip (continue)
                        if(ib_method_ops->getLagrangianStructureIsActivated(particle_idx,finest_ln) || isDeactivated)
                            continue;     
                        else
                        {
                            for(size_t i = 0; i < activeParticles.size(); i++)
                            {
                                double dist = std::sqrt(std::pow(particle_COM[particle_idx][0] - particle_COM[activeParticles[i]][0],2) + std::pow(particle_COM[particle_idx][1] - particle_COM[activeParticles[i]][1],2) + std::pow(particle_COM[particle_idx][2] - particle_COM[activeParticles[i]][2],2));
                                if(dist < 2.0 * particle_rad)
                                {
                                    isOverlapping = true;
                                    break;
                                }
                            }
                        }
                        if(!isOverlapping)
                        {
                            activateThese.push_back(particle_idx);
                            activeParticles.push_back(particle_idx);
                            break;
                        }
                    }
                    ib_method_ops->getLDataManager()->activateLagrangianStructures(activateThese, finest_ln);
                    activateThese.clear();
                    row++;
                }
            }
            /************************************************************************************************************************/

            /*************************************************Deactivation*********************************************************/
            // Deactivation of particles at the outlet
            std::vector<int> deactivateThese;
            for(auto particle_idx = activeParticles.begin(); particle_idx!=activeParticles.end();)
            {
                if((particle_COM[*particle_idx][0]+particle_rad) > Lx) //bug:considers only x direction
                {
                    deactivateThese.push_back(*particle_idx);
                    deactivatedParticles.push_back(*particle_idx);
                    particle_idx = activeParticles.erase(particle_idx);
                }
                else
                {
                    ++particle_idx;
                }
            }
            ib_method_ops->getLDataManager()->inactivateLagrangianStructures(deactivateThese, finest_ln);                   
            /************************************************************************************************************************/

            pout << "\n";
            pout << "At end of timestep # " << iteration_num << "\n";
            pout << "Simulation time is " << loop_time << "\n";
            pout << "+++++++++++++++++++++++++++++++++++++++++++++++++++\n";
            pout << "\n";

            // At specified intervals, write visualization and restart files,
            // print out timer data, and store hierarchy data for post
            // processing.
            iteration_num += 1;
            const bool last_step = !time_integrator->stepsRemaining();
            if (dump_viz_data && uses_visit && (iteration_num % viz_dump_interval == 0 || last_step))
            {
                pout << "\nWriting visualization files...\n\n";
                time_integrator->setupPlotData();
                visit_data_writer->writePlotData(patch_hierarchy, iteration_num, loop_time);
                silo_data_writer->writePlotData(iteration_num, loop_time);
            }
            if (dump_restart_data && (iteration_num % restart_dump_interval == 0 || last_step))
            {
                pout << "\nWriting restart files...\n\n";
                RestartManager::getManager()->writeRestartFile(restart_dump_dirname, iteration_num);
                std::string filename = restart_dump_dirname + "/activeParticles" + std::to_string(iteration_num) + ".dat";
                std::ofstream activeParticlesFile(filename);
                for(size_t i = 0; i < activeParticles.size(); i++)
                {
                    activeParticlesFile << activeParticles[i] << "\t";
                }
                activeParticlesFile << "\n";
                for(size_t i = 0; i < deactivatedParticles.size(); i++)
                {
                    activeParticlesFile << deactivatedParticles[i] << "\t";
                }
                activeParticlesFile.close();
            }
            if (dump_timer_data && (iteration_num % timer_dump_interval == 0 || last_step))
            {
                pout << "\nWriting timer data...\n\n";
                TimerManager::getManager()->print(plog);
            }
            if (dump_postproc_data && (iteration_num % postproc_data_dump_interval == 0 || last_step))
            {
                output_data(patch_hierarchy,
                            navier_stokes_integrator,
                            ib_method_ops->getLDataManager(),
                            iteration_num,
                            loop_time,
                            postproc_data_dump_dirname);
            }
        }

        // Cleanup Eulerian boundary condition specification objects (when
        // necessary).
        for (unsigned int d = 0; d < NDIM; ++d) delete u_bc_coefs[d];

    } // cleanup dynamically allocated objects prior to shutdown
} // main

void
output_data(Pointer<PatchHierarchy<NDIM> > patch_hierarchy,
            Pointer<INSHierarchyIntegrator> navier_stokes_integrator,
            LDataManager* l_data_manager,
            const int iteration_num,
            const double loop_time,
            const string& data_dump_dirname)
{
    plog << "writing hierarchy data at iteration " << iteration_num << " to disk" << endl;
    plog << "simulation time is " << loop_time << endl;

    // Write Cartesian data.
    string file_name = data_dump_dirname + "/" + "hier_data.";
    char temp_buf[128];
    sprintf(temp_buf, "%05d.samrai.%05d", iteration_num, IBTK_MPI::getRank());
    file_name += temp_buf;
    Pointer<HDFDatabase> hier_db = new HDFDatabase("hier_db");
    hier_db->create(file_name);
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    ComponentSelector hier_data;
    hier_data.setFlag(var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(),
                                                           navier_stokes_integrator->getCurrentContext()));
    hier_data.setFlag(var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getPressureVariable(),
                                                           navier_stokes_integrator->getCurrentContext()));
    patch_hierarchy->putToDatabase(hier_db->putDatabase("PatchHierarchy"), hier_data);
    hier_db->putDouble("loop_time", loop_time);
    hier_db->putInteger("iteration_num", iteration_num);
    hier_db->close();

    // Write Lagrangian data.
    const int finest_hier_level = patch_hierarchy->getFinestLevelNumber();
    Pointer<LData> X_data = l_data_manager->getLData("X", finest_hier_level);
    Vec X_petsc_vec = X_data->getVec();
    Vec X_lag_vec;
    VecDuplicate(X_petsc_vec, &X_lag_vec);
    l_data_manager->scatterPETScToLagrangian(X_petsc_vec, X_lag_vec, finest_hier_level);
    file_name = data_dump_dirname + "/" + "X.";
    sprintf(temp_buf, "%05d", iteration_num);
    file_name += temp_buf;
    PetscViewer viewer;
    PetscViewerASCIIOpen(PETSC_COMM_WORLD, file_name.c_str(), &viewer);
    VecView(X_lag_vec, viewer);
    PetscViewerDestroy(&viewer);
    VecDestroy(&X_lag_vec);
    return;
} // output_data
