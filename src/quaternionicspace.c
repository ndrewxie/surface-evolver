

#include "include.h"
#include <stdio.h>
#include <math.h> // For NAN
#include <float.h> // For FLT_EPSILON (if REAL is float)




// Bit masks and shifts for wrap encoding
#ifndef TWRAPBITS
#define TWRAPBITS 6
#define POSWRAP    1
#define WRAPMASK  037
#define ALLWRAPMASK 03737373737
#define NEGWRAP    WRAPMASK
#define WRAPNUM(x) ( (x)>(1<<(TWRAPBITS-2)) ? (x)-(1<<(TWRAPBITS-1)) : (x))
#endif
#define TERRDETECT  06060606060




/**************************************************************************
    Structure: QUATERNION
    Defines the QUATERNION structure
***************************************************************************/


typedef union QUATERNION_u
{
    struct { // We can even make the struct tag anonymous
        REAL w; 
        REAL x; 
        REAL y; 
        REAL z;
    } s; // <-- Give the struct member a name, like 's' (for struct)
    
    REAL QUATERNION_a[4];
} QUATERNION;


/**************************************************************************
    Function: Stereographic to QUATERNION
    Sends elements of fundamental domain to S3 in QUATERNIONic Space
***************************************************************************/
void StQ(REAL *point, QUATERNION *result) {
    // 1. Safety check for NaN
    if(isnan(point[0])){
        result->s.w=1; result->s.x=0; result->s.y=0; result->s.z=0;
        return;
    }

    // 2. Pre-calculate common terms
    REAL r_sq = point[0]*point[0] + point[1]*point[1] + point[2]*point[2];
    REAL denom = 1.0 + r_sq;
    result->s.w = (-1.0 + r_sq) / denom;
    result->s.x = (2.0 * point[0]) / denom; 
    result->s.y = (2.0 * point[1]) / denom;
    result->s.z = (2.0 * point[2]) / denom;
}

void MQ(QUATERNION *q1, QUATERNION *q2, QUATERNION *result) {
    // This temporary variable is critical to avoid errors
    // if q1 or q2 is the same variable as result.

    QUATERNION temp;

    // --- Step 1: Calculate temp = q1 * q2 ---
    // (This part is the same as your original)
    temp.s.w = q1->s.w * q2->s.w - q1->s.x * q2->s.x - q1->s.y * q2->s.y - q1->s.z * q2->s.z;
    temp.s.x = q1->s.w * q2->s.x + q1->s.x * q2->s.w + q1->s.y * q2->s.z - q1->s.z * q2->s.y;
    temp.s.y = q1->s.w * q2->s.y - q1->s.x * q2->s.z + q1->s.y * q2->s.w + q1->s.z * q2->s.x;
    temp.s.z = q1->s.w * q2->s.z + q1->s.x * q2->s.y - q1->s.y * q2->s.x + q1->s.z * q2->s.w;

    result->s.w = temp.s.w;
    result->s.x = temp.s.x;
    result->s.y = temp.s.y;
    result->s.z = temp.s.z;
}


/**************************************************************************
    Function: QUATERNION conjugation
    Applies accumulated rotations to a point
***************************************************************************/
void CQ(QUATERNION *q1, QUATERNION *q2, QUATERNION *result) {
    // This temporary variable is critical to avoid errors
    // if q1 or q2 is the same variable as result.

    QUATERNION temp;
    QUATERNION temp1;

    // --- Step 1: Calculate temp = q1 * q2 ---
    // (This part is the same as your original)
    temp.s.w = q1->s.w * q2->s.w - q1->s.x * q2->s.x - q1->s.y * q2->s.y - q1->s.z * q2->s.z;
    temp.s.x = q1->s.w * q2->s.x + q1->s.x * q2->s.w + q1->s.y * q2->s.z - q1->s.z * q2->s.y;
    temp.s.y = q1->s.w * q2->s.y - q1->s.x * q2->s.z + q1->s.y * q2->s.w + q1->s.z * q2->s.x;
    temp.s.z = q1->s.w * q2->s.z + q1->s.x * q2->s.y - q1->s.y * q2->s.x + q1->s.z * q2->s.w;

    // --- Step 2: Calculate result = temp * conjugate(q1) ---
    // (This part is new)
    // We are multiplying temp by (q1.w, -q1.x, -q1.y, -q1.z)
    
    temp1.s.w = temp.s.w * q1->s.w + temp.s.x * q1->s.x + temp.s.y * q1->s.y + temp.s.z * q1->s.z;
    temp1.s.x = temp.s.w * -q1->s.x + temp.s.x * q1->s.w - temp.s.y * q1->s.z + temp.s.z * q1->s.y;
    temp1.s.y = temp.s.w * -q1->s.y + temp.s.x * q1->s.z + temp.s.y * q1->s.w - temp.s.z * q1->s.x;
    temp1.s.z = temp.s.w * -q1->s.z - temp.s.x * q1->s.y + temp.s.y * q1->s.x + temp.s.z * q1->s.w;

    result->s.w = temp1.s.w;
    result->s.x = temp1.s.x;
    result->s.y = temp1.s.y;
    result->s.z = temp1.s.z;
}
/**************************************************************************
    Function: Stereographic to QUATERNION
    Sends elements of S3 in QUATERNIONic Space to fundamental domain
***************************************************************************/
 void QtS(QUATERNION *point, REAL *result){
    if (point->s.w>= 0.999999){
        for(int i =0; i<3;i++){
            result[i]=NAN;
        }
        return;
    }

    result[0] = point->s.x/(1-point->s.w);
    result[1] = point->s.y/(1-point->s.w);
    result[2] = point->s.z/(1-point->s.w);
}

void WtQ(WRAPTYPE wrap, QUATERNION *result){
    // 1. Start with Identity (1,0,0,0), NOT Zero
    result->s.w = 1;
    result->s.x = 0;
    result->s.y = 0;
    result->s.z = 0;

    QUATERNION temp = {0,0,0,0};
    QUATERNION * temp_p = &temp;

    for (int i = 1 ; i < 4 && wrap != 0 ; i++, wrap >>= TWRAPBITS )
    {
        REAL val = WRAPNUM(wrap & WRAPMASK);
        
        if (val != 0.0) {
            temp.QUATERNION_a[i] = val;
            CQ(temp_p, result, result); 
            temp.QUATERNION_a[i] = 0; // Reset for next loop
        }
    }
}

typedef struct {
    QUATERNION q;
    WRAPTYPE w;
} WrapEntry;

#define MAX_ENTRIES 125 // 5*5*5 possibilities
static WrapEntry lookup_table[MAX_ENTRIES];
static int table_initialized = 0;

void init_lookup_table() {
    int idx = 0;
    for (int x = -2; x <= 2; x++) {
        for (int y = -2; y <= 2; y++) {
            for (int z = -2; z <= 2; z++) {
                // Build wrap
                WRAPTYPE w = (x & WRAPMASK) | 
                             ((y & WRAPMASK) << TWRAPBITS) | 
                             ((z & WRAPMASK) << (2*TWRAPBITS));
                
                lookup_table[idx].w = w;
                WtQ(w, &lookup_table[idx].q); // Calculate and save Q
                idx++;
            }
        }
    }
    table_initialized = 1;
}

WRAPTYPE Fast_QtW(QUATERNION *target_q) {
    // Safety check: If the quaternion is Identity (or very close),
    // force return 0 immediately.
    // Add this at the top of Fast_QtW
    if (target_q->s.w < 0) {
        target_q->s.w *= -1;
        target_q->s.x *= -1;
        target_q->s.y *= -1;
        target_q->s.z *= -1;
    }

    if (fabs(target_q->s.w - 1.0) < 0.0001 &&
        fabs(target_q->s.x) < 0.0001 &&
        fabs(target_q->s.y) < 0.0001 &&
        fabs(target_q->s.z) < 0.0001) {
        return 0;
    }

    if (!table_initialized) init_lookup_table();

    REAL epsilon = 0.0001;
    
    // Just scan the pre-calculated list
    for (int i = 0; i < MAX_ENTRIES; i++) {
        REAL diff = fabs(target_q->s.w - lookup_table[i].q.s.w) + 
                    fabs(target_q->s.x - lookup_table[i].q.s.x) +
                    fabs(target_q->s.y - lookup_table[i].q.s.y) +
                    fabs(target_q->s.z - lookup_table[i].q.s.z);
                    
        if (diff < epsilon) return lookup_table[i].w;
    }
    return 0;
}

//Applies the wrap of the original coordinates to be that of the ones inside the domain

void quaternionic_space_wrap(
  REAL *x,    /* original coordinates */
  REAL *y,    /* wrapped coordinates  */
  WRAPTYPE wrap  /* encoded symmetry group element, TWRAPBITS bits per dimension */
){// 1. Guard Clause (from your first snippet)

    if (!x || !y) return; 

    // 2. Fast Path
    if (wrap == 0) {
        if (x != y) {
            for (int i = 0; i < 3; i++) y[i] = x[i];
        }
        return;
    }

    // 3. Transformation Path (Variables declared only when needed)
    QUATERNION temp, temp1, result;
    
    WtQ(wrap, &temp);
    StQ(x, &temp1);
    MQ(&temp, &temp1, &result); // Using 'result' to avoid in-place corruption
    QtS(&result, y);
}


/**
 * @brief Fills a 4x3 Jacobian matrix for the stereographic projection.
 *
 * This calculates the partial derivatives of the S^3 point (w,x',y',z')
 * with respect to the input R^3 point (x,y,z).
 *
 * @param point   Input 3D point (assumes point[0]=x, point[1]=y, point[2]=z).
 * @param matrix  Output 4x3 matrix.
 */
void StQ_Jacobian(REAL *point, REAL matrix[4][3]) {
    
    REAL x = point[0];
    REAL y = point[1];
    REAL z = point[2];

    // Pre-calculate squared terms
    REAL xx = x * x;
    REAL yy = y * y;
    REAL zz = z * z;

    // --- Pre-calculate common sub-expressions ---
    
    // r^2 = x^2 + y^2 + z^2
    REAL r_squared = xx + yy + zz;
    
    // The numerator part for the 'w' component
    // num_base = -1 + x^2 + y^2 + z^2
    REAL num_base = -1.0 + r_squared;
    
    // The base of the denominator
    // den_base = 1 + x^2 + y^2 + z^2
    REAL den_base = 1.0 + r_squared;
    
    // The squared denominator (den_base is always >= 1.0, so no div by zero)
    // den_squared = (1 + x^2 + y^2 + z^2)^2
    REAL den_squared = den_base * den_base;

    // --- Row 0: d(w) / d(x,y,z) ---
    matrix[0][0] = (-2.0 * x * num_base) / den_squared + (2.0 * x) / den_base;
    matrix[0][1] = (-2.0 * y * num_base) / den_squared + (2.0 * y) / den_base;
    matrix[0][2] = (-2.0 * z * num_base) / den_squared + (2.0 * z) / den_base;

    // --- Row 1: d(x') / d(x,y,z) ---
    matrix[1][0] = (-4.0 * xx) / den_squared + 2.0 / den_base;
    matrix[1][1] = (-4.0 * x * y) / den_squared;
    matrix[1][2] = (-4.0 * x * z) / den_squared;

    // --- Row 2: d(y') / d(x,y,z) ---
    matrix[2][0] = (-4.0 * x * y) / den_squared;
    matrix[2][1] = (-4.0 * yy) / den_squared + 2.0 / den_base;
    matrix[2][2] = (-4.0 * y * z) / den_squared;

    // --- Row 3: d(z') / d(x,y,z) ---
    matrix[3][0] = (-4.0 * x * z) / den_squared;
    matrix[3][1] = (-4.0 * y * z) / den_squared;
    matrix[3][2] = (-4.0 * zz) / den_squared + 2.0 / den_base;
}

void Q_to_matrix4x4(QUATERNION *q, REAL matrix[4][4]) {
    
    // Get components for readability
    REAL w = q->s.w;
    REAL x = q->s.x;
    REAL y = q->s.y;
    REAL z = q->s.z;

    // Pre-calculate squared terms for efficiency
    REAL ww = w * w;
    REAL xx = x * x;
    REAL yy = y * y;
    REAL zz = z * z;

    // Pre-calculate cross-terms
    REAL wx = w * x;
    REAL wy = w * y;
    REAL wz = w * z;
    REAL xy = x * y;
    REAL xz = x * z;
    REAL yz = y * z;

    // --- Row 0 ---
    matrix[0][0] = ww + xx + yy + zz;
    matrix[0][1] = 0.0;
    matrix[0][2] = 0.0;
    matrix[0][3] = 0.0;

    // --- Row 1 ---
    matrix[1][0] = 0.0;
    matrix[1][1] = ww + xx - yy - zz;
    matrix[1][2] = 2.0 * xy + 2.0 * wz;
    matrix[1][3] = 2.0 * xz - 2.0 * wy; // Note: My order matches your -2*w*y + 2*x*z

    // --- Row 2 ---
    matrix[2][0] = 0.0;
    matrix[2][1] = 2.0 * xy - 2.0 * wz;
    matrix[2][2] = ww - xx + yy - zz;
    matrix[2][3] = 2.0 * wx + 2.0 * yz;

    // --- Row 3 ---
    matrix[3][0] = 0.0;
    matrix[3][1] = 2.0 * xz + 2.0 * wy; // Note: My order matches your 2*w*y + 2*x*z
    matrix[3][2] = 2.0 * yz - 2.0 * wx; // Note: My order matches your -2*w*x + 2*y*z
    matrix[3][3] = ww - xx - yy + zz;
}

/**
 * @brief Fills a 3x4 Jacobian matrix for the inverse stereographic projection.
 *
 * This calculates the partial derivatives of the R^3 point (x,y,z)
 * with respect to the input S^3 point (w,x',y',z').
 *
 * @param q       Input 4D quaternion (assumes q->s.w=a, q->s.x=b, etc.).
 * @param matrix  Output 3x4 matrix.
 */
void QtS_Jacobian(QUATERNION *q, REAL matrix[3][4]) {

    REAL w = q->s.w;
    REAL x = q->s.x;
    REAL y = q->s.y;
    REAL z = q->s.z;

    // --- Pre-calculate denominator ---
    // This is the (1 - a) term
    REAL den_base = 1.0 - w;

    // --- Safety Check ---
    // Check if (1 - w) is zero (or very close).
    // This corresponds to the "point at infinity" and is undefined.
    // We use a small epsilon for safe floating-point comparison.
    if (fabs(den_base) < FLT_EPSILON) {
        // Fill matrix with NaN (Not a Number)
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 4; j++) {
                matrix[i][j] = NAN;
            }
        }
        return; // Stop
    }

    // --- Pre-calculate common terms ---
    REAL den_squared = den_base * den_base;
    REAL inv_den_base = 1.0 / den_base;

    // --- Row 0 ---
    matrix[0][0] = x / den_squared; // This is b/Power(1-a,2)
    matrix[0][1] = inv_den_base;    // This is 1/(1-a)
    matrix[0][2] = 0.0;
    matrix[0][3] = 0.0;

    // --- Row 1 ---
    matrix[1][0] = y / den_squared; // This is c/Power(1-a,2)
    matrix[1][1] = 0.0;
    matrix[1][2] = inv_den_base;    // This is 1/(1-a)
    matrix[1][3] = 0.0;

    // --- Row 2 ---
    matrix[2][0] = z / den_squared; // This is d/Power(1-a,2)
    matrix[2][1] = 0.0;
    matrix[2][2] = 0.0;
    matrix[2][3] = inv_den_base;    // This is 1/(1-a)
}


/**
 * @brief Multiplies two matrices (A * B) and stores the result in C.
 *
 * @param rowsA Rows in matrix A (and C)
 * @param colsA Rows in matrix A, which must equal rows in matrix B
 * @param colsB Columns in matrix B (and C)
 * @param matA  Matrix A (as a [rowsA][colsA] array)
 * @param matB  Matrix B (as a [colsA][colsB] array)
 * @param matC  Output matrix C (as a [rowsA][colsB] array)
 */
void matrix_multiply(int rowsA, int colsA, int colsB,
                     REAL matA[rowsA][colsA],
                     REAL matB[colsA][colsB],
                     REAL matC[rowsA][colsB])
{
    // Note: This function doesn't check if colsA (from A)
    // is the same as the row dimension passed for B.
    // We assume the caller passed the correct dimensions.
    
    int m = rowsA; // Rows of A and C
    int n = colsA; // Cols of A / Rows of B
    int p = colsB; // Cols of B and C

    // Loop over each row 'i' of the result matrix C
    for (int i = 0; i < m; i++) {
        
        // Loop over each column 'j' of the result matrix C
        for (int j = 0; j < p; j++) {
            
            // Initialize this element of C to zero
            matC[i][j] = 0.0;
            
            // This is the "dot product" loop
            // Sum up the products of A's row 'i' and B's col 'j'
            for (int k = 0; k < n; k++) {
                matC[i][j] += matA[i][k] * matB[k][j];
            }
        }
    }
}



void quaternionic_space_form_pullback(
  REAL *x,    /* original coordinates */
  REAL *xform, /* pulled back form (output) */
  REAL *yform,    /* wrapped form (input)  */
  WRAPTYPE wrap  /* encoded symmetry group element */
)
{
    printf("I am here!\n");
    fflush(stdout);
    if (!x || !xform || !yform) {
    fprintf(stderr, "Error: NULL pointer passed to pullback.\n");
    return;
}

  QUATERNION qrot;
  QUATERNION * qrot_p = &qrot;
  
  // --- Matrices ---
  REAL StQ_Matrix[4][3]; 
  REAL QMatrix[4][4];
  REAL QtS_Matrix[3][4];
  
  REAL Temp_Matrix[3][4]; 
  REAL Result_Matrix[3][3]; 

  QUATERNION y;
  QUATERNION * y_p = &y;

  WtQ(wrap, qrot_p);
  StQ(x, y_p);
  MQ(qrot_p, y_p, y_p); 

  StQ_Jacobian(x, StQ_Matrix);      
  Q_to_matrix4x4(qrot_p, QMatrix);  
  QtS_Jacobian(y_p, QtS_Matrix);    

    // --- DEBUG BLOCK START ---
fprintf(stderr, "DEBUG: wrap=%d\n", (int)wrap);

// Check 1: Did WtQ give us a valid rotation?
fprintf(stderr, "DEBUG: QMatrix[0][0]=%f (Should be approx 1.0 or -1.0 if Identity)\n", QMatrix[0][0]);

// Check 2: Is the StQ Jacobian vanishing? (Happens if x is very large)
fprintf(stderr, "DEBUG: StQ_Matrix[0][0]=%f\n", StQ_Matrix[0][0]);

// Check 3: Is the Final Result zero?
fprintf(stderr, "DEBUG: Result_Matrix[0][0]=%f\n", Result_Matrix[0][0]);

// Check 4: Is the INPUT form zero? (If so, output is always zero)
fprintf(stderr, "DEBUG: yform=[%f, %f, %f]\n", yform[0], yform[1], yform[2]);
// --- DEBUG BLOCK END ---

  matrix_multiply(3, 4, 4, QtS_Matrix, QMatrix, Temp_Matrix);
  matrix_multiply(3, 4, 3, Temp_Matrix, StQ_Matrix, Result_Matrix);
  
  for(int i=0; i<3; i++){
      yform[i] = 0.0;
      for(int j=0; j<3; j++){
          yform[i] += Result_Matrix[j][i] * xform[j];
      }
  }
}

WRAPTYPE quaternionic_space_compose(
  WRAPTYPE wrap1, 
  WRAPTYPE wrap2  
)
{ 
    QUATERNION a,b,c;
    QUATERNION *a_p=&a;
    QUATERNION *b_p=&b;
    QUATERNION *c_p=&c;
    WtQ(wrap1,a_p);
    WtQ(wrap2,b_p);
    MQ(a_p,b_p,c_p);
    
    return Fast_QtW(c_p);
}



WRAPTYPE quaternionic_space_inverse(WRAPTYPE wrap) {
    QUATERNION a;
    QUATERNION *a_p=&a;
    WtQ(wrap,a_p);
    for (int i = 1; i < 4; i++)
    {
        a_p->QUATERNION_a[i]=-a_p->QUATERNION_a[i];
    }
    
    return Fast_QtW(a_p);
}
