#include "pluto.h"

/* ********************************************************************* */
long long factorial(int n)
/*!
 * Calculate the value of factorial of a given integer.
 *
 * \param [in]  n  integer value.
 *
 * \return  Value of factorial for the given integer.
 *********************************************************************** */
{
  if (n<=1) return 1;
  return n*factorial(n-1);
}


/* ********************************************************************* */
long long double_factorial(int n)
/*!
 * Calculate the value of double factorial of a given integer.
 *
 * \param [in]  n  integer value.
 *
 * \return  Value of double factorial for the given integer.
 *********************************************************************** */

{
  if (n <= 0) return 1; // Base case
  return n * double_factorial(n - 2);
}




/* ********************************************************************* */
double calLegPolyL(int l, double x)
/*!
 * Calculate the value of Legendre polynomial of order l at x from the
 * following recursion relation,
 * \f[
 *      P_{0}(x)   = 1, \\
 *      P_{1}(x)   = x, \\
 *    l P_{l}(x) = (2l-1)xP_{l-1}(x) - (l-1)P_{l-2}(x).
 * \f]
 *
 * \param [in]  l   order of the legendre polynomial.
 * \param [in]  x   coordibnate where the function value will be
 *                           calculated.
 *
 * \return  Value of Legendre polynomial of order l at x.
 *********************************************************************** */
{
  int i;
  double P_l[l+1];

  P_l[0]=1.0; P_l[1]=x;

  if (l==0){
    return P_l[0];

  }else if (l==1){
    return P_l[1];

  }else{
    for (i=2; i<l+1; i++){
      P_l[i] = ((double)(2*i-1)*x*P_l[i-1]-(double)(i-1)*P_l[i-2])/(double)i;
    }
    return P_l[l];
  }
}


/* ********************************************************************* */
double P_mm(int m, double x)
/*!
 * Calculate the value of the associated Legendre polynomial at x
 * analytically if the order and degree are the same from the folowwing
 * equation.
 * \f[
 *    P_{m,m}(x) = (-1)^m (2m-1)!! (1-x^2)^{m/2}
 * \f]
 *
 * \param [in]  m   degree/order of associated legendre polynomial.
 * \param [in]  x   coordibnate where the function value will be
 *                  calculated.
 *
 * \return  Value of P_{m,m} at x.
 *********************************************************************** */
{
  if (m==0){
    return 1.0;

  }else{
    return pow(-1,m)*(double)double_factorial(2*m-1)*pow(1.0-x*x,(double)m/2);
  }
}


/* ********************************************************************* */
double calassocLegPolyLM(int l, int m, double assLegPoly1, double assLegPoly2, double x)
/*!
 * Calculate the value of associated Legendre polynomial P_{l,m}(x).
 * The function uses the following recursion relations.
 * \f[
 *    (l-m) P_{l,m}(x) = x*(2l-1)P_{l-1,m}(x) - (l+m-1)*P_{l-2,m}(x)
 *                       \qquad {\rm if} \quad l-m \gtrequal 2}, \\
 *    P_{l,m}(x) = x*(2m+1)P_{m,m}(x) \qquad {\rm if} \quad l = m+1, \\
 *    P_{l,m}(x) = P_{m,m}(x) \qquad {\rm if} \quad l = m.
 * \f]
 *
 *
 * \param [in]  l            degree of the associated Legendre polynomial.
 * \param [in]  m            order of the associated Legendre polynomial.
 * \param [in]  x            coordibnate where the function value will be
 *                           calculated.
 * \param [in]  assLegPoly1  value of P_{l-1,m} at x.
 * \param [in]  assLegPoly2  value of P_{l-2,m} at x.
 *
 * \return  Value of the associated Legendre polynomial of order (l,m) at x.
 *********************************************************************** */
{
  double assLegPoly;

  if (l == m){
    return P_mm(m,x);

  }else if (l == m+1){
    return x*(double)(2*m+1)*P_mm(m,x);

  }else{
    assLegPoly = (x*(double)(2.*l-1)*assLegPoly1 - (double)(l+m-1)*assLegPoly2)/(double)(l-m);
    return assLegPoly;
  }
}
