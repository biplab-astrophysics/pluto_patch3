

void   InitializePolytropicCoeff();
double Gamma(double);
double Pressure(double);
double GetSoundSpeed(double rho);
double InternalEnergy(double);
void   SoundSpeed2 (const State *, int, int, int, Grid *);
void   Enthalpy (double **, double *, int, int);
