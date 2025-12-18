// ---------------------------------------------------------------------
// Copyright (c) Sagar Nayak (2025)
// All rights reserved.
// 
// This file is distributed under the 3-clause BSD license
// ---------------------------------------------------------------------

#include<iostream>
#include<fstream>
#include<vector>
#include<sstream>
#include<filesystem>
#include<cmath>

int main(int argc, char *argv[]){
   int no_of_particles = atoi(argv[1]);
   double time, xcom, ycom, zcom;
   double xvel, yvel, zvel;
   double xrotvel, yrotvel, zrotvel, torquex, torquey,torquez;
   double radius = 0.1;
   int particle_id;

   std::string filename = "ParticlesDump/dem_out.dat";
   std::ifstream file(filename);
   int lineCount = 0;
   std::string line;
   while(std::getline(file, line)){
	      lineCount ++;
   }
   file.close();
  
   int repeat= (int)(lineCount/(no_of_particles+3)); 
   system("mkdir temp_txt_files"); 
   std::ifstream parent(filename);
    for(int i=1; i<=repeat; i++){
      parent >> time;
      std::cout << time << std::endl; 
      std::ofstream child("temp_txt_files/" + std::to_string(i) + ".txt");
      child << time << "\n";
      for(int j=1;j<=no_of_particles;j++){
        parent >> particle_id;
        parent >> xcom;
        parent >> ycom;
	      parent >> zcom;
        parent >> xvel;
        parent >> yvel;
        parent >> zvel;
        parent >> xrotvel;
        parent >> yrotvel;
        parent >> zrotvel;
        parent >> torquex;
        parent >> torquey;
        parent >> torquez;
        child << xcom << "\t" << ycom << "\t" << zcom << "\t" << radius << "\t"
              << xvel << "\t" << yvel << "\t" << zvel << "\t"
              << xrotvel << "\t" << yrotvel << "\t" << zrotvel << "\n";
      }
      child.close();
    }
    parent.close();
    
    //write vtk files
    double x, y, z, r;
    double velx, vely, velz;
    double rotvelx, rotvely, rotvelz;
    int type;
    system("rm -r ParticlesDump/vtk");
    if(!(std::filesystem::exists("ParticlesDump/vtk") && std::filesystem::is_directory("ParticlesDump/vtk")))
      system("mkdir ParticlesDump/vtk");
      
    for(int i = 1; i <= repeat; i++){ 
      std::ifstream readtxt("temp_txt_files/" + std::to_string(i) + ".txt");
      std::string line;

      std::vector<std::vector<double>> coordinates;
      std::vector<std::vector<double>> velocities;
      std::vector<std::vector<double>> rotVelocities;
      
      while(std::getline(readtxt,line)){
        std::istringstream iss(line);
              
        if(!(iss >> x >> y >> z >> r >> velx >> vely >> velz >> rotvelx >> rotvely >> rotvelz))
            continue;
        
        std::vector<double> coord = {x,y,z};
        std::vector<double> vel = {velx, vely, velz};
        std::vector<double> rotvel = {rotvelx, rotvely, rotvelz};
        coordinates.push_back(coord);
        velocities.push_back(vel);
        rotVelocities.push_back(rotvel);
      }

      // Output VTK file
      std::ofstream vtkFile("ParticlesDump/vtk/coordinates" + std::to_string(i) + ".vtk");
      if (!vtkFile.is_open()) {
          std::cerr << "Error opening file.\n";
          return 1;
      }

      // Write VTK header
      vtkFile << "# vtk DataFile Version 3.0\n";
      vtkFile << "vtk output\n";
      vtkFile << "ASCII\n";
      vtkFile << "DATASET POLYDATA\n";

      // Write points
      vtkFile << "POINTS " << coordinates.size() << " float\n";
      for (const auto& coord : coordinates) {
          vtkFile << coord[0] << " " << coord[1] << " " << coord[2] << "\n";
      }
      vtkFile << "POINT_DATA " << coordinates.size() << std::endl;
      vtkFile << "\n" << "SCALARS rho float" << std::endl;
      vtkFile << "LOOKUP_TABLE default" << std::endl;
      for (const auto& vel : velocities) {
          vtkFile << 1.0 << std::endl;
      }

      vtkFile << "\n" << "SCALARS tag float" << std::endl;
      vtkFile << "LOOKUP_TABLE default" << std::endl;
      for (const auto& coord : coordinates) {
          if(coord[0] < 0.2 || coord[0] > 7.0)
            vtkFile << 0.0 << std::endl;
          else
            vtkFile << 1.0 << std::endl;
      }

      //write velocity
      vtkFile << "\n" << "VECTORS velocity float" << std::endl;
      for (const auto& vel : velocities) {
          vtkFile << vel[0] << " " << vel[1] << " " << vel[2] << std::endl;
      }

      //write angular velocity
      vtkFile << "\n" << "VECTORS angular_velocity float" << std::endl;
      for (const auto& rotvel : rotVelocities) {
          vtkFile << rotvel[2] << std::endl;// << " " << rotvel[1] << " " << rotvel[2] << std::endl;
      }
      vtkFile.close();
    }

    //read wallParticleInfo.dat and write wallParticleInfo.vtk
    std::ifstream wallParticleInfo("wallParticleInfo.dat");
    std::string wallline;
    std::vector<std::vector<double>> coordinates;
    std::vector<double> particleType;
    while(std::getline(wallParticleInfo, wallline))
    {
        std::istringstream iss(wallline);
        double x, y, z, r;
        double TYPE;
        if(!(iss >> x >> y >> z >> r >> TYPE))
            continue;
        std::vector<double> coord = {x, y, z, r};
        coordinates.push_back(coord);
        particleType.push_back(TYPE);
    }

    // vtk of wallParticles
    std::ofstream wallParticleVTK("ParticlesDump/vtk/wallParticleInfo.vtk");
    wallParticleVTK << "# vtk DataFile Version 3.0\n";
    wallParticleVTK << "Wall particles\n";
    wallParticleVTK << "ASCII\n";
    wallParticleVTK << "DATASET POLYDATA\n";

    // Write points
    wallParticleVTK << "POINTS " << coordinates.size() << " float\n";
    for (const auto& coord : coordinates) {
        wallParticleVTK << coord[0] << " " << coord[1] << " " << coord[2] << "\n";
    }
    wallParticleVTK << "POINT_DATA " << coordinates.size() << "\n";
    wallParticleVTK << "SCALARS type float\n";
    wallParticleVTK << "LOOKUP_TABLE default\n";
    for (const auto& TYPE : particleType) {
        wallParticleVTK << TYPE << "\n";
    }
    wallParticleVTK << "SCALARS radius float\n";
    wallParticleVTK << "LOOKUP_TABLE default\n";
    for (const auto& coord : coordinates) {
        wallParticleVTK << coord[3] << "\n";
    }
    wallParticleVTK.close();
    system ("rm -rf temp_txt_files");
}
