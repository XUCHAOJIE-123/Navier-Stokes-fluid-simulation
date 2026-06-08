// Navier-Stokes fluid simulation based on Jos Stam's paper:
// http://www.dgp.toronto.edu/people/stam/reality/Research/pdf/GDC03.pdf

// Global variables
NavierStokesFluidSolver fluidSolver;
double fluidViscosity, fluidDiffusion, velocityScaleFactor, particleVelocityScale;
float maxMouseVelocity; // Limits mouse input to prevent extreme fluid forces
float previousMouseX = 1, previousMouseY = 1; 
int numberOfParticles;
Particle[] particles; 
int particleColor = color(255); 

void setup() {
  size(768, 768); 
  background(0, 0, 80); 
  
  // Initialize fluid solver and simulation parameters
  fluidSolver = new NavierStokesFluidSolver();
  numberOfParticles = (int)pow(2, 16); // 65,536 particles
  particles = new Particle[numberOfParticles];
  fluidViscosity = 0.00025; // Controls fluid thickness (lower = less resistance)
  fluidDiffusion = 0.03; // Controls how quickly fluid spreads
  velocityScaleFactor = 10; // Scales mouse input to fluid forces
  maxMouseVelocity = 10; // Caps mouse movement speed for smoother interaction
  initializeParticles(); 
}

void initializeParticles() {
  for (int i = 0; i < numberOfParticles - 1; i++) {
    particles[i] = new Particle();
    particles[i].x = random(width); 
    particles[i].y = random(height); 
  }
}

void draw() {
  updateMouseInteraction(); // Apply mouse movement as fluid forces
  clearCanvas(); 
  double timeStep = 1.0 / frameRate; // Time step based on frame rate for smooth updates
  fluidSolver.updateSimulation(timeStep, fluidViscosity, fluidDiffusion); // Update fluid dynamics
  particleVelocityScale = velocityScaleFactor * 60.0 / frameRate; // Adjust particle speed based on frame rate
  renderParticles(); 
}

void clearCanvas() {
	fill(0, 0, 120);
	rect(0, 0, width, height);
}

// Update particle positions based on fluid velocity and draw them
void renderParticles() {
  int gridSize = NavierStokesFluidSolver.GRID_SIZE; // Fluid grid resolution (16x16)
  float cellHeight = height / gridSize; // Cell size
  float cellWidth = width / gridSize; 
  
  for (Particle particle : particles) {
    if (particle != null) {
      // Find the grid cell containing the particle
      int cellX = floor(particle.x / cellWidth);
      int cellY = floor(particle.y / cellHeight);
      
      // Get fluid velocity at the particle's grid cell
      float velocityX = (float)fluidSolver.getVelocityX(cellX, cellY);
      float velocityY = (float)fluidSolver.getVelocityY(cellX, cellY);
      
      // Calculate particle's local position within the cell
      float localX = particle.x - cellX * cellWidth - cellWidth / 2;
      float localY = particle.y - cellY * cellHeight - cellHeight / 2;
      
      // Determine neighboring cells for interpolation
      int neighborX, neighborY, xDirection, yDirection;
      if (localX > 0) {
        neighborX = Math.min(gridSize, cellX + 1);
        xDirection = 1;
      } else {
        neighborX = Math.max(0, cellX - 1);
        xDirection = -1;
      }
      if (localY > 0) {
        neighborY = Math.min(gridSize, cellY + 1);
        yDirection = 1;
      } else {
        neighborY = Math.max(0, cellY - 1);
        yDirection = -1;
      }
      
      // Get velocities at neighboring cells
      float velocityXNeighborX = (float)fluidSolver.getVelocityX(neighborX, cellY);
      float velocityXNeighborY = (float)fluidSolver.getVelocityX(cellX, neighborY);
      float velocityXNeighborXY = (float)fluidSolver.getVelocityX(neighborX, neighborY);
      float velocityYNeighborX = (float)fluidSolver.getVelocityY(neighborX, cellY);
      float velocityYNeighborY = (float)fluidSolver.getVelocityY(cellX, neighborY);
      float velocityYNeighborXY = (float)fluidSolver.getVelocityY(neighborX, neighborY);
      
      // Interpolate velocities to get smooth fluid motion at particle's position
      velocityX = lerp(
        lerp(velocityX, velocityXNeighborX, xDirection * localX / cellWidth),
        lerp(velocityXNeighborY, velocityXNeighborXY, xDirection * localX / cellWidth),
        yDirection * localY / cellHeight
      );
      velocityY = lerp(
        lerp(velocityY, velocityYNeighborX, xDirection * localX / cellWidth),
        lerp(velocityYNeighborY, velocityYNeighborXY, xDirection * localX / cellWidth),
        yDirection * localY / cellHeight
      );
      
      // Update particle position based on fluid velocity
      particle.x += velocityX * particleVelocityScale;
      particle.y += velocityY * particleVelocityScale;
      
      // Wrap particles around canvas edges
      if (particle.x < 0 || particle.x >= width) {
        particle.x = random(width);
      }
      if (particle.y < 0 || particle.y >= height) {
        particle.y = random(height);
      }
      
      // Draw particle as a single white pixel
      set((int)particle.x, (int)particle.y, particleColor);
    }
  }
}

// Apply mouse movement as a force to the fluid
void updateMouseInteraction() {
  // Ensure mouse coordinates are valid (avoid edge cases)
  mouseX = max(1, mouseX);
  mouseY = max(1, mouseY);
  
  int gridSize = NavierStokesFluidSolver.GRID_SIZE;
  float cellHeight = height / gridSize;
  float cellWidth = width / gridSize;
  
  float mouseVelocityX = mouseX - previousMouseX;
  float mouseVelocityY = mouseY - previousMouseY;
  
  // Find the grid cell under the mouse
  int cellX = floor(mouseX / cellWidth);
  int cellY = floor(mouseY / cellHeight);
  
  // Apply mouse movement as a force to the fluid
  fluidSolver.applyForce(cellX, cellY, mouseVelocityX, mouseVelocityY);
  
  previousMouseX = mouseX;
  previousMouseY = mouseY;
}

// single particle in the simulation
class Particle {
  float x, y; 
}

