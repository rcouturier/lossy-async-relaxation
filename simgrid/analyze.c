/**
 * \file
 * \brief Implementation definitive de l'encodage et decodage Analyze
 *
 * \author Franck Nicoud
 * \author Ming Chau
 * \author Bruno Tayllamin
 * \author Ramiro Moreno
 */

#include<stdio.h>
#include<assert.h>
#include<string.h>
#include<stdlib.h>
#include<math.h>

#include"analyze.h"


#define LINE_LENGTH 1024

/**
 * Test de compatibilite de l'architecture
 *
 */

int checkCompat()
{
  return((sizeof(short int) == 2) && (sizeof(float) == 4) &&
      sizeof(int) == 4);
}


/**
 * Inversion des octets d'un entier 16 bit
 *
 */

void swapBinary_short_int(binary_short_int *i16)
{
  unsigned char tmp;

  tmp = i16->bytes[0];
  i16->bytes[0] = i16->bytes[1];
  i16->bytes[1] = tmp;
}


/**
 * Inversion des octets d'un flottant 32 bit
 *
 */

void swapBinary_float(binary_float *f32)
{
  unsigned char tmp;

  tmp = f32->bytes[0];
  f32->bytes[0] = f32->bytes[3];
  f32->bytes[3] = tmp;
  tmp = f32->bytes[1];
  f32->bytes[1] = f32->bytes[2];
  f32->bytes[2] = tmp;
}


/**
 * Inversion des octets d'un entier 32 bit
 *
 */

void swapBinary_int(binary_int *i32)
{
  unsigned char tmp;

  tmp = i32->bytes[0];
  i32->bytes[0] = i32->bytes[3];
  i32->bytes[3] = tmp;
  tmp = i32->bytes[1];
  i32->bytes[1] = i32->bytes[2];
  i32->bytes[2] = tmp;
}


/**
 * Conversion d'un champ de caracteres en chaine de caracteres
 *
 */

void mem2str(int n_byte, char *str, unsigned char *mem)
{
  int i;

  if(n_byte <= 0) return;

  memcpy(str,mem,n_byte);
  i = n_byte;
  do {
    str[i--] = '\0';
  } while(i>=0 && str[i]<0);
}


/**
 * Ecriture d'une chaine de caractere vers une zone memoire
 *
 */

void str2mem(int n_byte, char *str, unsigned char *mem)
{
  memcpy(mem,str,n_byte);
}


/**
 * Lecture d'un entier 32 bit non aligne stocke en memoire
 *
 */

int mem2int(unsigned char *mem, int swap)
{
  binary_int i32;

  memcpy(i32.bytes,mem,sizeof(int));
  if(swap) swapBinary_int(& i32);
  return(i32.val);
}


/**
 * Ecriture d'un entier 32 bit vers une zone memoire
 *
 */

void int2mem(int val, unsigned char *mem, int swap)
{
  binary_int i32;

  memcpy(i32.bytes,& val,sizeof(int));
  if(swap) swapBinary_int(& i32);
  memcpy(mem,i32.bytes,sizeof(int));
}


/**
 * Lecture d'un entier 16 bit non aligne stocke en memoire
 *
 */

short int mem2short_int(unsigned char *mem, int swap)
{
  binary_short_int i16;

  memcpy(i16.bytes,mem,sizeof(short int));
  if(swap) swapBinary_short_int(& i16);
  return(i16.val);
}


/**
 * Ecriture d'un entier 16 bit vers une zone memoire
 *
 */

void short_int2mem(short int val, unsigned char *mem, int swap)
{
  binary_short_int i16;

  memcpy(i16.bytes,& val,sizeof(short int));
  if(swap) swapBinary_short_int(& i16);
  memcpy(mem,i16.bytes,sizeof(short int));
}


/**
 * Lecture d'un flottant 32 bit non aligne stocke en memoire
 *
 */

float mem2float(unsigned char *mem, int swap)
{
  binary_float f32;

  memcpy(f32.bytes,mem,sizeof(float));
  if(swap) swapBinary_float(& f32);
  return(f32.val);
}


/**
 * Ecriture d'un flottant 32 bit vers une zone memoire
 *
 */

void float2mem(float val, unsigned char *mem, int swap)
{
  binary_float f32;

  memcpy(f32.bytes,& val,sizeof(float));
  if(swap) swapBinary_float(& f32);
  memcpy(mem,f32.bytes,sizeof(float));
}


/**
 * Verification de la validite d'une image complete Analyze
 *
 */

int imageExist(char *name)
{
  FILE *hdr_file, *img_file;
  char buffer1[LINE_LENGTH], buffer2[LINE_LENGTH];

  strcpy(buffer1,name);
  strcpy(buffer2,name);
  strcat(buffer1,".hdr");
  strcat(buffer2,".img");

  hdr_file = fopen(buffer1,"r");
  img_file = fopen(buffer2,"r");

  if(hdr_file == NULL || img_file == NULL) {
    if(hdr_file != NULL) fclose(hdr_file);
    if(img_file != NULL) fclose(img_file);
    return(0);
  } else {
    fclose(hdr_file);
    fclose(img_file);
    return(1);
  }
}


/**
 * Verification de la presente de l'entete Analyze
 *
 */

int headerExist(char *name)
{
  FILE *hdr_file;
  char buffer1[LINE_LENGTH];

  strcpy(buffer1,name);
  strcat(buffer1,".hdr");

  hdr_file = fopen(buffer1,"r");

  if(hdr_file == NULL) {
    return(0);
  } else {
    fclose(hdr_file);
    return(1);
  }
}


#define HDR_BUFFER_LEN 512

/**
 * Lecture de l'entete Analyze complet
 *
 */

int readAnalyzeHeader(analyze_t *ana, char *image)
{
  unsigned char raw_hdr[HDR_BUFFER_LEN];
  char fname[LINE_LENGTH];
  FILE *hdr_file;
  int ierr, swap, i;
  binary_short_int i16;

  ana->raw_img = NULL;
  ana->n_byte_img = 0;

  strcpy(fname,image);
  strcat(fname,".hdr");
  hdr_file = fopen(fname,"r");
  if(hdr_file == NULL) {
    printf("cannot open %s\n",fname);
    return(1);
  }
  ierr = (fread(raw_hdr,1,HDR_BUFFER_LEN,hdr_file) == HDR_BUFFER_LEN);
  if(ierr != 0) {
    printf("error while reading %s\n",fname);
    return(1);
  }
  fclose(hdr_file);

  memcpy(i16.bytes,raw_hdr+OFS_DIME_DIM,sizeof(short int));
  if(i16.val < 0 || i16.val > 15) ana->do_swap = swap = 1;
  else ana->do_swap = swap = 0;


  /* HK section */
  ana->hk_sizeof_hdr = mem2int(raw_hdr+OFS_HK_SIZEOF_HDR,swap);

  mem2str(LEN_HK_DATA_TYPE,ana->hk_data_type,raw_hdr+OFS_HK_DATA_TYPE);

  mem2str(LEN_HK_DB_NAME,ana->hk_db_name,raw_hdr+OFS_HK_DB_NAME);

  ana->hk_extents = mem2int(raw_hdr+OFS_HK_EXTENTS,swap);

  ana->hk_session_error = mem2short_int(raw_hdr+OFS_HK_SESSION_ERROR,swap);

  mem2str(LEN_HK_REGULAR,ana->hk_regular,raw_hdr+OFS_HK_REGULAR);

  mem2str(LEN_HK_HKEY_UN0,ana->hk_hkey_un0,raw_hdr+OFS_HK_HKEY_UN0);


  /* DIME section */
  for(i=0; i<LEN_DIME_DIM; i++) ana->dime_dim[i] = mem2short_int(
      raw_hdr + sizeof(short int)*i + OFS_DIME_DIM,swap);

  mem2str(LEN_DIME_VOX_UNITS,ana->dime_vox_units,raw_hdr+OFS_DIME_VOX_UNITS);

  mem2str(LEN_DIME_CAL_UNITS,ana->dime_cal_units,raw_hdr+OFS_DIME_CAL_UNITS);

  ana->dime_unused1 = mem2short_int(raw_hdr+OFS_DIME_UNUSED1,swap);

  ana->dime_datatype = mem2short_int(raw_hdr+OFS_DIME_DATATYPE,swap);

  ana->dime_bitpix = mem2short_int(raw_hdr+OFS_DIME_BITPIX,swap);

  ana->dime_dim_un0 = mem2short_int(raw_hdr+OFS_DIME_DIM_UN0,swap);

  for(i=0; i<LEN_DIME_PIXDIM; i++) ana->dime_pixdim[i] = mem2float(
      raw_hdr + sizeof(float)*i + OFS_DIME_PIXDIM,swap);

  ana->dime_vox_offset = mem2float(raw_hdr+OFS_DIME_VOX_OFFSET,swap);

  ana->dime_funused1 = mem2float(raw_hdr+OFS_DIME_FUNUSED1,swap);

  ana->dime_funused2 = mem2float(raw_hdr+OFS_DIME_FUNUSED2,swap);

  ana->dime_funused3 = mem2float(raw_hdr+OFS_DIME_FUNUSED3,swap);

  ana->dime_cal_max = mem2float(raw_hdr+OFS_DIME_CAL_MAX,swap);

  ana->dime_cal_min = mem2float(raw_hdr+OFS_DIME_CAL_MIN,swap);

  ana->dime_compressed = mem2int(raw_hdr+OFS_DIME_COMPRESSED,swap);

  ana->dime_verified = mem2int(raw_hdr+OFS_DIME_VERIFIED,swap);

  ana->dime_glmax = mem2int(raw_hdr+OFS_DIME_GLMAX,swap);

  ana->dime_glmin = mem2int(raw_hdr+OFS_DIME_GLMIN,swap);


  /* HISTORY section */
  mem2str(LEN_HIST_DESCRIP,ana->hist_descrip,raw_hdr+OFS_HIST_DESCRIP);

  mem2str(LEN_HIST_AUX_FILE,ana->hist_aux_file,raw_hdr+OFS_HIST_AUX_FILE);

  ana->hist_orient = raw_hdr[OFS_HIST_ORIENT];

  for(i=0; i<LEN_HIST_ORIGIN; i++) ana->hist_origin[i] = mem2short_int(
      raw_hdr + sizeof(short int)*i + OFS_HIST_ORIGIN,swap);

  mem2str(LEN_HIST_GENERATED,ana->hist_generated,raw_hdr+OFS_HIST_GENERATED);

  mem2str(LEN_HIST_SCANNUM,ana->hist_scannum,raw_hdr+OFS_HIST_SCANNUM);

  mem2str(LEN_HIST_PATIENT_ID,ana->hist_patient_id,raw_hdr+OFS_HIST_PATIENT_ID);

  mem2str(LEN_HIST_EXP_DATE,ana->hist_exp_date,raw_hdr+OFS_HIST_EXP_DATE);

  mem2str(LEN_HIST_EXP_TIME,ana->hist_exp_time,raw_hdr+OFS_HIST_EXP_TIME);

  mem2str(LEN_HIST_HIST_UN0,ana->hist_hist_un0,raw_hdr+OFS_HIST_HIST_UN0);

  ana->hist_views = mem2int(raw_hdr+OFS_HIST_VIEWS,swap);

  ana->hist_vols_added = mem2int(raw_hdr+OFS_HIST_VOLS_ADDED,swap);

  ana->hist_start_field = mem2int(raw_hdr+OFS_HIST_START_FIELD,swap);

  ana->hist_field_skip = mem2int(raw_hdr+OFS_HIST_FIELD_SKIP,swap);

  ana->hist_omax = mem2int(raw_hdr+OFS_HIST_OMAX,swap);

  ana->hist_omin = mem2int(raw_hdr+OFS_HIST_OMIN,swap);

  ana->hist_smax = mem2int(raw_hdr+OFS_HIST_SMAX,swap);

  ana->hist_smin = mem2int(raw_hdr+OFS_HIST_SMIN,swap);

  return(0);
}


/**
 * Affichage de tout l'entete Analyze
 *
 */

void printAnalyseHeader(analyze_t *ana)
{
  int i;

  printf("\n*** HEADER INFORMATION ***\n");
  printf("** change endianness = %i\n",ana->do_swap);
  printf("** HK section **\n");
  printf("* sizeof_hdr = %i\n",ana->hk_sizeof_hdr);
  printf("* data_type = %s\n",ana->hk_data_type);
  printf("* db_name = %s\n",ana->hk_db_name);
  printf("* extents = %i\n",ana->hk_extents);
  printf("* session_error = %hi\n",ana->hk_session_error);
  printf("* regular = %s\n",ana->hk_regular);
  printf("* hkey_un0 = %s\n",ana->hk_hkey_un0);
  printf("** DIME section **\n");
  printf("* dim =");
  for(i=0; i<LEN_DIME_DIM; i++) printf(" %hi",ana->dime_dim[i]);
  printf("\n");
  printf("* vox_units = %s\n",ana->dime_vox_units);
  printf("* cal_units = %s\n",ana->dime_cal_units);
  printf("* unused1 = %hi\n",ana->dime_unused1);
  printf("* datatype = %hi\n",ana->dime_datatype);
  printf("* bitpix = %hi\n",ana->dime_bitpix);
  printf("* dim_un0 = %hi\n",ana->dime_dim_un0);
  printf("* pixdim =");
  for(i=0; i<LEN_DIME_PIXDIM; i++) printf(" %f",ana->dime_pixdim[i]);
  printf("\n");
  printf("* vox_offset = %f\n",ana->dime_vox_offset);
  printf("* funused1 = %f\n",ana->dime_funused1);
  printf("* funused2 = %f\n",ana->dime_funused2);
  printf("* funused3 = %f\n",ana->dime_funused3);
  printf("* cal_max = %f\n",ana->dime_cal_max);
  printf("* cal_min = %f\n",ana->dime_cal_min);
  printf("* compressed = %i\n",ana->dime_compressed);
  printf("* verified = %i\n",ana->dime_verified);
  printf("* gl_max = %i\n",ana->dime_glmax);
  printf("* gl_min = %i\n",ana->dime_glmin);
  printf("** HISTORY section **\n");
  printf("* descrip = %s\n",ana->hist_descrip);
  printf("* aux_file = %s\n",ana->hist_aux_file);
  printf("* orient = %u\n",(unsigned int)ana->hist_orient);
  printf("* origin =");
  for(i=0; i<LEN_HIST_ORIGIN; i++) printf(" %hi",ana->hist_origin[i]);
  printf("\n");
  printf("* generated = %s\n",ana->hist_generated);
  printf("* scannum = %s\n",ana->hist_scannum);
  printf("* patient_id = %s\n",ana->hist_patient_id);
  printf("* exp_date = %s\n",ana->hist_exp_date);
  printf("* exp_time = %s\n",ana->hist_exp_time);
  printf("* hist_un0 = %s\n",ana->hist_hist_un0);
  printf("* views = %i\n",ana->hist_views);
  printf("* vols_added = %i\n",ana->hist_vols_added);
  printf("* start_field = %i\n",ana->hist_start_field);
  printf("* field_skip = %i\n",ana->hist_field_skip);
  printf("* omax = %i\n",ana->hist_omax);
  printf("* omin = %i\n",ana->hist_omin);
  printf("* smax = %i\n",ana->hist_smax);
  printf("* smin = %i\n",ana->hist_smin);
  printf("*** END OF HEADER INFORMATION ***\n\n");
}


/**
 * Creation d'un fichier entete Analyze
 *
 */

int writeAnalyzeHeader(analyze_t *ana, char *image)
{
  unsigned char raw_hdr[HDR_BUFFER_LEN];
  char fname[LINE_LENGTH];
  FILE *hdr_file;
  int ierr, swap, i;

  if(ana->hk_sizeof_hdr > HDR_BUFFER_LEN) {
    printf("raw header buffer overflow : ");
    printf("modify HDR_BUFFER_LEN and recompile\n");
    return(1);
  }

  strcpy(fname,image);
  strcat(fname,".hdr");
  hdr_file = fopen(fname,"w");
  if(hdr_file == NULL) {
    printf("cannot open %s\n",fname);
    return(1);
  }

  for(i=0; i<HDR_BUFFER_LEN; i++) raw_hdr[i] = 0;
  swap = ana->do_swap;

  /* HK section */
  int2mem(ana->hk_sizeof_hdr,raw_hdr+OFS_HK_SIZEOF_HDR,swap);

  str2mem(LEN_HK_DATA_TYPE,ana->hk_data_type,raw_hdr+OFS_HK_DATA_TYPE);

  str2mem(LEN_HK_DB_NAME,ana->hk_db_name,raw_hdr+OFS_HK_DB_NAME);

  int2mem(ana->hk_extents,raw_hdr+OFS_HK_EXTENTS,swap);

  short_int2mem(ana->hk_session_error,raw_hdr+OFS_HK_SESSION_ERROR,swap);

  str2mem(LEN_HK_REGULAR,ana->hk_regular,raw_hdr+OFS_HK_REGULAR);

  str2mem(LEN_HK_HKEY_UN0,ana->hk_hkey_un0,raw_hdr+OFS_HK_HKEY_UN0);


  /* DIME section */
  for(i=0; i<LEN_DIME_DIM; i++) short_int2mem(ana->dime_dim[i],
      raw_hdr + sizeof(short int)*i + OFS_DIME_DIM,swap);

  str2mem(LEN_DIME_VOX_UNITS,ana->dime_vox_units,raw_hdr+OFS_DIME_VOX_UNITS);

  str2mem(LEN_DIME_CAL_UNITS,ana->dime_cal_units,raw_hdr+OFS_DIME_CAL_UNITS);

  short_int2mem(ana->dime_unused1,raw_hdr+OFS_DIME_UNUSED1,swap);

  short_int2mem(ana->dime_datatype,raw_hdr+OFS_DIME_DATATYPE,swap);

  short_int2mem(ana->dime_bitpix,raw_hdr+OFS_DIME_BITPIX,swap);

  short_int2mem(ana->dime_dim_un0,raw_hdr+OFS_DIME_DIM_UN0,swap);

  for(i=0; i<LEN_DIME_PIXDIM; i++) float2mem(ana->dime_pixdim[i],
      raw_hdr + sizeof(float)*i + OFS_DIME_PIXDIM,swap);

  float2mem(ana->dime_vox_offset,raw_hdr+OFS_DIME_VOX_OFFSET,swap);

  float2mem(ana->dime_funused1,raw_hdr+OFS_DIME_FUNUSED1,swap);

  float2mem(ana->dime_funused2,raw_hdr+OFS_DIME_FUNUSED2,swap);

  float2mem(ana->dime_funused3,raw_hdr+OFS_DIME_FUNUSED3,swap);

  float2mem(ana->dime_cal_max,raw_hdr+OFS_DIME_CAL_MAX,swap);

  float2mem(ana->dime_cal_min,raw_hdr+OFS_DIME_CAL_MIN,swap);

  int2mem(ana->dime_compressed,raw_hdr+OFS_DIME_COMPRESSED,swap);

  int2mem(ana->dime_verified,raw_hdr+OFS_DIME_VERIFIED,swap);

  int2mem(ana->dime_glmax,raw_hdr+OFS_DIME_GLMAX,swap);

  int2mem(ana->dime_glmin,raw_hdr+OFS_DIME_GLMIN,swap);


  /* HISTORY section */
  str2mem(LEN_HIST_DESCRIP,ana->hist_descrip,raw_hdr+OFS_HIST_DESCRIP);

  str2mem(LEN_HIST_AUX_FILE,ana->hist_aux_file,raw_hdr+OFS_HIST_AUX_FILE);

  raw_hdr[OFS_HIST_ORIENT] = ana->hist_orient;

  for(i=0; i<LEN_HIST_ORIGIN; i++) short_int2mem(ana->hist_origin[i],
      raw_hdr + sizeof(short int)*i + OFS_HIST_ORIGIN,swap);

  str2mem(LEN_HIST_GENERATED,ana->hist_generated,raw_hdr+OFS_HIST_GENERATED);

  str2mem(LEN_HIST_SCANNUM,ana->hist_scannum,raw_hdr+OFS_HIST_SCANNUM);

  str2mem(LEN_HIST_PATIENT_ID,ana->hist_patient_id,raw_hdr+OFS_HIST_PATIENT_ID);

  str2mem(LEN_HIST_EXP_DATE,ana->hist_exp_date,raw_hdr+OFS_HIST_EXP_DATE);

  str2mem(LEN_HIST_EXP_TIME,ana->hist_exp_time,raw_hdr+OFS_HIST_EXP_TIME);

  str2mem(LEN_HIST_HIST_UN0,ana->hist_hist_un0,raw_hdr+OFS_HIST_HIST_UN0);

  int2mem(ana->hist_views,raw_hdr+OFS_HIST_VIEWS,swap);

  int2mem(ana->hist_vols_added,raw_hdr+OFS_HIST_VOLS_ADDED,swap);

  int2mem(ana->hist_start_field,raw_hdr+OFS_HIST_START_FIELD,swap);

  int2mem(ana->hist_field_skip,raw_hdr+OFS_HIST_FIELD_SKIP,swap);

  int2mem(ana->hist_omax,raw_hdr+OFS_HIST_OMAX,swap);

  int2mem(ana->hist_omin,raw_hdr+OFS_HIST_OMIN,swap);

  int2mem(ana->hist_smax,raw_hdr+OFS_HIST_SMAX,swap);

  int2mem(ana->hist_smin,raw_hdr+OFS_HIST_SMIN,swap);

  ierr = (fwrite(raw_hdr,1,ana->hk_sizeof_hdr,hdr_file) < ana->hk_sizeof_hdr);
  if(ierr != 0) {
    printf("error while writing %s\n",fname);
    return(1);
  }
  fclose(hdr_file);

  return(0);
}


/**
 * Dimensions de l'image
 *
 */

void getDims(analyze_t *ana, int dims[3])
{
  dims[0] = ana->dime_dim[1];
  dims[1] = ana->dime_dim[2];
  dims[2] = ana->dime_dim[3];
}


/**
 * Encodage de l'image
 *
 */

int getNbytesPix(analyze_t *ana)
{
  switch(ana->dime_datatype) {
  case(2):
    return(1);
  case(4):
    return(2);
  case(16):
    return(4);
  default:
    return(0);
  }
}


/**
 * Chargement d'une image Analyze complete
 *
 */

int readAnalyze(analyze_t *ana, char *image)
{
  int ierr, dims[3], npix, n_byte;
  char fname[LINE_LENGTH];
  FILE *img_file;

  ierr = readAnalyzeHeader(ana,image);
  if(ierr != 0) {
    printf("failed to read header of %s\n",image);
    return(1);
  }
  getDims(ana,dims);
  npix = dims[0]*dims[1]*dims[2];
  assert(npix > 0);
  n_byte = getNbytesPix(ana);
  if(n_byte <= 0) {
    printf("image data encoding not supported (see datatype field)\n");
    return(1);
  }
  assert(n_byte > 0);
  ana->raw_img = calloc(npix,n_byte);
  if(ana->raw_img == NULL) {
    printf("failed to allocate memory for %s\n",fname);
    return(1);
  }

  strcpy(fname,image);
  strcat(fname,".img");
  img_file = fopen(fname,"r");
  if(img_file == NULL) {
    printf("cannot open %s\n",fname);
    return(1);
  }
  ierr = (fread(ana->raw_img,n_byte,npix,img_file) != npix);
  if(ierr != 0) {
    printf("error while reading %s\n",fname);
    return(1);
  }
  fclose(img_file);
  ana->n_byte_img = npix*n_byte;

  return(0);
}


/**
 * Destruction de l'objet image Analyze
 *
 */

void freeAnalyze(analyze_t *ana)
{
  free(ana->raw_img);
  ana->raw_img = NULL;
  ana->n_byte_img = 0;
}


/**
 * Taille des voxels
 *
 */

void getVox(analyze_t *ana, float vox[3])
{
  vox[0] = ana->dime_pixdim[1];
  vox[1] = ana->dime_pixdim[2];
  vox[2] = ana->dime_pixdim[3];
}


/**
 * Origine de l'image
 *
 */

void getOrigin(analyze_t *ana, int origin[3])
{
  origin[0] = ana->hist_origin[0];
  origin[1] = ana->hist_origin[1];
  origin[2] = ana->hist_origin[2];
}


/**
 * Conversion en encodage flottant simple precision
 *
 */

int getFloatImage(analyze_t *ana, float *x)
{
  int nbytes, i, p, npix, dims[3], flag;
  unsigned char *image;

  getDims(ana,dims);
  npix = dims[0]*dims[1]*dims[2];
  nbytes = getNbytesPix(ana);
  if(ana->raw_img == NULL) {
    printf("image data not loaded, cannot get float image\n");
    return(1);
  }
  image = ana->raw_img;
  flag = ana->do_swap;

  switch(nbytes) {
  case(1):
    for(i=0; i<npix; i++) x[i] = (float)image[i];
    break;
  case(2):
    for(p=i=0; i<npix; i++,p+=2) {
      binary_short_int tmp16;

      memcpy(tmp16.bytes,image+p,2);
      if(flag) swapBinary_short_int(& tmp16);
      x[i] = (float)tmp16.val;
    }
    break;
  case(4):
    for(p=i=0; i<npix; i++,p+=4) {
      binary_float tmp32;

      memcpy(tmp32.bytes,image+p,4);
      if(flag) swapBinary_float(& tmp32);
      x[i] = tmp32.val;
    }
    break;
  default:
    printf("unsupported datatype in getFloatImage\n");
    return(1);
    break;
  }

  return(0);
}
