/** \addtogroup analyze Encodage et decodage Analyze
 * @{
 */

/**
 * \file
 * \brief Description et entetes du protocole Analyze
 *
 * \author Franck Nicoud
 * \author Ming Chau
 * \author Bruno Tayllamin
 * \author Ramiro Moreno
 */

/** @} */

#ifndef ANALYZE_H
#define ANALYZE_H

typedef union {
  short int val;
  unsigned short int uval;
  unsigned char bytes[2];
} binary_short_int;


typedef union {
  float val;
  unsigned char bytes[4];
} binary_float;


typedef union {
  int val;
  unsigned int uval;
  unsigned char bytes[4];
} binary_int;


extern int checkCompat();

extern void swapBinary_short_int(binary_short_int *i16);

extern void swapBinary_float(binary_float *f32);

extern void swapBinary_int(binary_int *i32);

extern void mem2str(int n_byte, char *str, unsigned char *mem);

extern void str2mem(int n_byte, char *str, unsigned char *mem);

extern int mem2int(unsigned char *mem, int swap);

extern void int2mem(int val, unsigned char *mem, int swap);

extern short int mem2short_int(unsigned char *mem, int swap);

extern void short_int2mem(short int val, unsigned char *mem, int swap);

extern float mem2float(unsigned char *mem, int swap);

extern void float2mem(float val, unsigned char *mem, int swap);

extern int imageExist(char *name);

extern int headerExist(char *name);


#define LEN_HK_DATA_TYPE 10
#define LEN_HK_DB_NAME 18
#define LEN_HK_REGULAR 1
#define LEN_HK_HKEY_UN0 1

#define LEN_DIME_DIM 8
#define LEN_DIME_VOX_UNITS 4
#define LEN_DIME_CAL_UNITS 8
#define LEN_DIME_PIXDIM 8

#define LEN_HIST_DESCRIP 80
#define LEN_HIST_AUX_FILE 24
#define LEN_HIST_ORIGIN 5
#define LEN_HIST_GENERATED 10
#define LEN_HIST_SCANNUM 10
#define LEN_HIST_PATIENT_ID 10
#define LEN_HIST_EXP_DATE 10
#define LEN_HIST_EXP_TIME 10
#define LEN_HIST_HIST_UN0 3


#define OFS_HK_SIZEOF_HDR 0
#define OFS_HK_DATA_TYPE 4
#define OFS_HK_DB_NAME 14
#define OFS_HK_EXTENTS 32
#define OFS_HK_SESSION_ERROR 36
#define OFS_HK_REGULAR 38
#define OFS_HK_HKEY_UN0 39

#define OFS_DIME_DIM 40
#define OFS_DIME_VOX_UNITS 56
#define OFS_DIME_CAL_UNITS 60
#define OFS_DIME_UNUSED1 68
#define OFS_DIME_DATATYPE 70
#define OFS_DIME_BITPIX 72
#define OFS_DIME_DIM_UN0 74
#define OFS_DIME_PIXDIM 76
#define OFS_DIME_VOX_OFFSET 108
#define OFS_DIME_FUNUSED1 112
#define OFS_DIME_FUNUSED2 116
#define OFS_DIME_FUNUSED3 120
#define OFS_DIME_CAL_MAX 124
#define OFS_DIME_CAL_MIN 128
#define OFS_DIME_COMPRESSED 132
#define OFS_DIME_VERIFIED 136
#define OFS_DIME_GLMAX 140
#define OFS_DIME_GLMIN 144

#define OFS_HIST_DESCRIP 148
#define OFS_HIST_AUX_FILE 228
#define OFS_HIST_ORIENT 252
#define OFS_HIST_ORIGIN 253
#define OFS_HIST_GENERATED 263
#define OFS_HIST_SCANNUM 273
#define OFS_HIST_PATIENT_ID 283
#define OFS_HIST_EXP_DATE 293
#define OFS_HIST_EXP_TIME 303
#define OFS_HIST_HIST_UN0 313
#define OFS_HIST_VIEWS 316
#define OFS_HIST_VOLS_ADDED 320
#define OFS_HIST_START_FIELD 324
#define OFS_HIST_FIELD_SKIP 328
#define OFS_HIST_OMAX 332
#define OFS_HIST_OMIN 336
#define OFS_HIST_SMAX 340
#define OFS_HIST_SMIN 344


typedef struct {
  int hk_sizeof_hdr; //= fread(fid,1,'int32');
  char hk_data_type[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hk_db_name[19]; //= mysetstr(fread(fid,18,'uchar'))';
  int hk_extents; //= fread(fid,1,'int32');
  short int hk_session_error; //= fread(fid,1,'int16');
  char hk_regular[2]; //= mysetstr(fread(fid,1,'uchar'))';
  char hk_hkey_un0[2]; //= mysetstr(fread(fid,1,'uchar'))';

  short int dime_dim[8]; //= fread(fid,8,'int16')';
  char dime_vox_units[5]; //= mysetstr(fread(fid,4,'uchar'))';
  char dime_cal_units[9]; //= mysetstr(fread(fid,8,'uchar'))';
  short int dime_unused1; //= fread(fid,1,'int16');
  short int dime_datatype; //= fread(fid,1,'int16');
  short int dime_bitpix; //= fread(fid,1,'int16');
  short int dime_dim_un0; //= fread(fid,1,'int16');
  float dime_pixdim[8]; //= fread(fid,8,'float')';
  float dime_vox_offset; //= fread(fid,1,'float');
  float dime_funused1; //= fread(fid,1,'float');
  float dime_funused2; //= fread(fid,1,'float');
  float dime_funused3; //= fread(fid,1,'float');
  float dime_cal_max; //= fread(fid,1,'float');
  float dime_cal_min; //= fread(fid,1,'float');
  int dime_compressed; //= fread(fid,1,'int32');
  int dime_verified; //= fread(fid,1,'int32');
  int dime_glmax; //= fread(fid,1,'int32');
  int dime_glmin; //= fread(fid,1,'int32');

  char hist_descrip[81]; //= mysetstr(fread(fid,80,'uchar'))';
  char hist_aux_file[25]; //= mysetstr(fread(fid,24,'uchar'))';
  unsigned char hist_orient; //= fread(fid,1,'uchar');
  short int hist_origin[5]; //= fread(fid,5,'int16')';
  char hist_generated[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hist_scannum[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hist_patient_id[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hist_exp_date[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hist_exp_time[11]; //= mysetstr(fread(fid,10,'uchar'))';
  char hist_hist_un0[4]; //= mysetstr(fread(fid,3,'uchar'))';
  int hist_views; //= fread(fid,1,'int32');
  int hist_vols_added; //= fread(fid,1,'int32');
  int hist_start_field; // fread(fid,1,'int32');
  int hist_field_skip; //= fread(fid,1,'int32');
  int hist_omax; //= fread(fid,1,'int32');
  int hist_omin; //= fread(fid,1,'int32');
  int hist_smax; //= fread(fid,1,'int32');
  int hist_smin; //= fread(fid,1,'int32');

  unsigned char *raw_img;
  int n_byte_img;

  int do_swap;
} analyze_t;


extern int readAnalyzeHeader(analyze_t *ana, char *image);

extern void printAnalyseHeader(analyze_t *ana);

extern int writeAnalyzeHeader(analyze_t *ana, char *image);

extern void getDims(analyze_t *ana, int dims[3]);

extern int getNbytesPix(analyze_t *ana);

extern int readAnalyze(analyze_t *ana, char *image);

extern void freeAnalyze(analyze_t *ana);

extern void getVox(analyze_t *ana, float vox[3]);

extern void getOrigin(analyze_t *ana, int origin[3]);

extern int getFloatImage(analyze_t *ana, float *x);


#endif
