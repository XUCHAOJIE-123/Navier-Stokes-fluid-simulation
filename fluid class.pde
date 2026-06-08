// Fluid solver class: Implements the Navier-Stokes equations
class NavierStokesFluidSolver {
  final static int GRID_SIZE = 16; // Fluid grid resolution (16x16 cells)
  final static int TOTAL_CELLS = (GRID_SIZE + 2) * (GRID_SIZE + 2); // Includes boundary cells
  double[] velocityX = new double[TOTAL_CELLS]; // X-component of fluid velocity
  double[] velocityY = new double[TOTAL_CELLS]; // Y-component of fluid velocity
  double[] previousVelocityX = new double[TOTAL_CELLS]; // Previous X velocity for calculations
  double[] previousVelocityY = new double[TOTAL_CELLS]; // Previous Y velocity for calculations
  double[] temporaryArray = new double[TOTAL_CELLS]; // Temporary array for swapping data

  // Get velocity components at a grid cell
  double getVelocityX(int x, int y) {
    return velocityX[index(x + 1, y + 1)];
  }

  double getVelocityY(int x, int y) {
    return velocityY[index(x + 1, y + 1)];
  }

  // Apply a force (e.g., from mouse movement) to a grid cell
  void applyForce(int cellX, int cellY, double forceX, double forceY) {
    cellX += 1; // Adjust for boundary cells
    cellY += 1;
    double currentVelocityX = velocityX[index(cellX, cellY)];
    double currentVelocityY = velocityY[index(cellX, cellY)];
    
    // Blend new force with existing velocity for smooth effect
    velocityX[index(cellX, cellY)] = (forceX != 0) ? lerp((float)forceX, (float)currentVelocityX, 0.85f) : currentVelocityX;
    velocityY[index(cellX, cellY)] = (forceY != 0) ? lerp((float)forceY, (float)currentVelocityY, 0.85f) : currentVelocityY;
  }

  // Update the fluid simulation for one time step
  void updateSimulation(double timeStep, double viscosity, double diffusion) {
    updateVelocity(velocityX, velocityY, previousVelocityX, previousVelocityY, viscosity, timeStep);
  }

  // Convert 2D grid coordinates to 1D array index
  int index(int i, int j) {
    return i + (GRID_SIZE + 2) * j;
  }

  // Swap two arrays using a temporary array
  void swapArrays(double[] array1, double[] array2) {
    arraycopy(array1, 0, temporaryArray, 0, TOTAL_CELLS);
    arraycopy(array2, 0, array1, 0, TOTAL_CELLS);
    arraycopy(temporaryArray, 0, array2, 0, TOTAL_CELLS);
  }

  // Diffuse velocity or density across the grid
  void diffuse(int boundaryType, double[] current, double[] previous, double diffusionRate, double timeStep) {
    double diffusionConstant = timeStep * diffusionRate * GRID_SIZE * GRID_SIZE;
    for (int k = 0; k < 20; k++) { // Iterate 20 times for stability
      for (int i = 1; i <= GRID_SIZE; i++) {
        for (int j = 1; j <= GRID_SIZE; j++) {
          current[index(i, j)] = (previous[index(i, j)] + diffusionConstant * (
            current[index(i - 1, j)] + current[index(i + 1, j)] +
            current[index(i, j - 1)] + current[index(i, j + 1)]
          )) / (1 + 4 * diffusionConstant);
        }
      }
      setBoundaryConditions(boundaryType, current);
    }
  }

  // Advect (move) velocity or density based on fluid flow
  void advect(int boundaryType, double[] current, double[] previous, double[] velocityX, double[] velocityY, double timeStep) {
    double timeStepScaled = timeStep * GRID_SIZE;
    for (int i = 1; i <= GRID_SIZE; i++) {
      for (int j = 1; j <= GRID_SIZE; j++) {
        double x = i - timeStepScaled * velocityX[index(i, j)];
        double y = j - timeStepScaled * velocityY[index(i, j)];
        if (x < 0.5) x = 0.5;
        if (x > GRID_SIZE + 0.5) x = GRID_SIZE + 0.5;
        int i0 = (int)x;
        int i1 = i0 + 1;
        if (y < 0.5) y = 0.5;
        if (y > GRID_SIZE + 0.5) y = GRID_SIZE + 0.5;
        int j0 = (int)y;
        int j1 = j0 + 1;
        double s1 = x - i0;
        double s0 = 1 - s1;
        double t1 = y - j0;
        double t0 = 1 - t1;
        current[index(i, j)] = s0 * (
          t0 * previous[index(i0, j0)] + t1 * previous[index(i0, j1)]
        ) + s1 * (
          t0 * previous[index(i1, j0)] + t1 * previous[index(i1, j1)]
        );
      }
    }
    setBoundaryConditions(boundaryType, current);
  }

  // Set boundary conditions for the fluid grid
  void setBoundaryConditions(int boundaryType, double[] array) {
    for (int i = 1; i <= GRID_SIZE; i++) {
      array[index(0, i)] = (boundaryType == 1) ? -array[index(1, i)] : array[index(1, i)];
      array[index(GRID_SIZE + 1, i)] = (boundaryType == 1) ? -array[index(GRID_SIZE, i)] : array[index(GRID_SIZE, i)];
      array[index(i, 0)] = (boundaryType == 2) ? -array[index(i, 1)] : array[index(i, 1)];
      array[index(i, GRID_SIZE + 1)] = (boundaryType == 2) ? -array[index(i, GRID_SIZE)] : array[index(i, GRID_SIZE)];
    }
    array[index(0, 0)] = 0.5 * (array[index(1, 0)] + array[index(0, 1)]);
    array[index(0, GRID_SIZE + 1)] = 0.5 * (array[index(1, GRID_SIZE + 1)] + array[index(0, GRID_SIZE)]);
    array[index(GRID_SIZE + 1, 0)] = 0.5 * (array[index(GRID_SIZE, 0)] + array[index(GRID_SIZE + 1, 1)]);
    array[index(GRID_SIZE + 1, GRID_SIZE + 1)] = 0.5 * (array[index(GRID_SIZE, GRID_SIZE + 1)] + array[index(GRID_SIZE + 1, GRID_SIZE)]);
  }

  // Update velocity field (main fluid dynamics step)
  void updateVelocity(double[] velX, double[] velY, double[] prevVelX, double[] prevVelY, double viscosity, double timeStep) {
    diffuse(1, velX, velX, viscosity, timeStep); // Diffuse X velocity
    diffuse(2, velY, velY, viscosity, timeStep); // Diffuse Y velocity
    projectVelocity(velX, velY, prevVelX, prevVelY); // Ensure incompressibility
  }

  // Project velocity to ensure the fluid is incompressible (no divergence)
  void projectVelocity(double[] velX, double[] velY, double[] pressure, double[] divergence) {
    double cellSize = 1.0 / GRID_SIZE;
    for (int i = 1; i <= GRID_SIZE; i++) {
      for (int j = 1; j <= GRID_SIZE; j++) {
        divergence[index(i, j)] = -0.5 * cellSize * (
          velX[index(i + 1, j)] - velX[index(i - 1, j)] +
          velY[index(i, j + 1)] - velY[index(i, j - 1)]
        );
        pressure[index(i, j)] = 0;
      }
    }
    setBoundaryConditions(0, divergence);
    setBoundaryConditions(0, pressure);
    
    for (int k = 0; k < 20; k++) { // Iterate to solve pressure
      for (int i = 1; i <= GRID_SIZE; i++) {
        for (int j = 1; j <= GRID_SIZE; j++) {
          pressure[index(i, j)] = (
            divergence[index(i, j)] +
            pressure[index(i - 1, j)] +
            pressure[index(i + 1, j)] +
            pressure[index(i, j - 1)] +
            pressure[index(i, j + 1)]
          ) / 4;
        }
      }
      setBoundaryConditions(0, pressure);
    }
    
    for (int i = 1; i <= GRID_SIZE; i++) {
      for (int j = 1; j <= GRID_SIZE; j++) {
        velX[index(i, j)] -= 0.5 * (pressure[index(i + 1, j)] - pressure[index(i - 1, j)]) / cellSize;
        velY[index(i, j)] -= 0.5 * (pressure[index(i, j + 1)] - pressure[index(i, j - 1)]) / cellSize;
      }
    }
    setBoundaryConditions(1, velX);
    setBoundaryConditions(2, velY);
  }
}