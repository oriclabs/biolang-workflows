/*
 * json.h: a small JSON reader for the samples' results, and the few helpers
 * that read BioLang's wire values out of it.
 *
 * BioLang answers every call with JSON text (see biolang.h). json_parse
 * turns it into a tree of Json nodes; the j* functions walk the tree and
 * understand the wire tags the samples meet: {"$dna": "ACGT"} (and $rna,
 * $protein) read as a string, {"$float": "NaN"} as a number, and
 * {"$table": {"columns": [...], "rows": [[...]]}} through jcol / jcell.
 */
#ifndef SAMPLES_JSON_H
#define SAMPLES_JSON_H

#include <stddef.h>

typedef enum { J_NULL, J_BOOL, J_NUMBER, J_STRING, J_ARRAY, J_OBJECT } JsonType;

typedef struct Json {
    JsonType type;
    int boolean;          /* J_BOOL */
    double number;        /* J_NUMBER */
    int is_integer;       /* J_NUMBER written without '.', 'e' or 'E' */
    long long integer;    /* J_NUMBER, when is_integer */
    char *string;         /* J_STRING, UTF-8, NUL-terminated */
    size_t count;         /* J_ARRAY, J_OBJECT: number of items */
    struct Json **items;  /* J_ARRAY, J_OBJECT: the values */
    char **keys;          /* J_OBJECT: the keys, in order */
} Json;

/* Parses JSON text; NULL if it is not valid JSON. Free with json_free. */
Json *json_parse(const char *text);
void json_free(Json *json);

/* An object's member, or NULL. A $record or $map is looked into. */
const Json *jget(const Json *object, const char *key);
/* The object holding a record's or map's fields ($record and $map
 * unwrapped): its count, keys and items list them. */
const Json *jfields(const Json *value);
/* An array's item i (also a $set or $tuple), or NULL past the end. */
const Json *jat(const Json *array, size_t i);
/* Items of an array, $set or $tuple; rows of a $table; 0 otherwise. */
size_t jlen(const Json *value);

/* A number, also {"$float": "NaN" | "Infinity" | "-Infinity"}. */
double jnum(const Json *value);
/* An integer (a number written without a fraction). */
long long jint(const Json *value);
/* A string, also the letters of {"$dna" | "$rna" | "$protein": ...}. */
const char *jstr(const Json *value);
/* 1 for true, 0 for false. */
int jbool(const Json *value);
/* 1 for JSON null (BioLang nil) or a missing value. */
int jnil(const Json *value);

/* Tables: the column index of a name (-1 if absent), and one cell. */
int jcol(const Json *table, const char *column);
const Json *jcell(const Json *table, size_t row, const char *column);

#endif
