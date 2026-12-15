/*
 * sample.h: what every C sample shares.
 *
 *   - a session, and eval / call / set that return the result's value as a
 *     parsed Json tree (json.h) and stop the program on an error;
 *   - Text, a growing string for writing host data as wire JSON;
 *   - the repository root and paths under it;
 *   - the two number formats the expected output uses.
 *
 * Every string the library returns is freed here, right after it is parsed.
 */
#ifndef SAMPLES_SAMPLE_H
#define SAMPLES_SAMPLE_H

#include <stddef.h>
#include <stdint.h>

#include "biolang.h"
#include "json.h"

/* Opens a session, or stops the program. */
uint64_t open_session(void);

/*
 * Runs BioLang source / calls a builtin (or a function the session defined)
 * with a JSON array of wire values / sets a session variable from a wire
 * value. Each returns the result's "value" (free it with json_free); what
 * BioLang printed goes to stdout. On an error the message goes to stderr and
 * the program stops.
 */
Json *eval(uint64_t session, const char *source);
Json *call(uint64_t session, const char *name, const char *arguments);
void set(uint64_t session, const char *name, const char *value);

/*
 * eval and call with printf-style text: callf(s, "gc_content", "[%s]", seq)
 * writes the arguments array from a format.
 */
Json *evalf(uint64_t session, const char *format, ...);
Json *callf(uint64_t session, const char *name, const char *format, ...);

/*
 * Calls name(value, ...) where value came back from BioLang: it is written
 * out again with to_wire. `more` is the rest of the argument list as JSON
 * text, e.g. ", \"gene\"", or "" for none.
 */
Json *call_on(uint64_t session, const char *name, const Json *value, const char *more);

/*
 * Like eval and call, but an error does not stop the program: NULL is
 * returned and, if kind is not NULL, the error's kind (e.g. "NameError") is
 * copied into it.
 */
Json *try_eval(uint64_t session, const char *source, char kind[64]);
Json *try_call(uint64_t session, const char *name, const char *arguments, char kind[64]);

/* A growing string. Start with Text t = {0}; free t.data when done. */
typedef struct {
    char *data;
    size_t length;
    size_t capacity;
} Text;

void text_printf(Text *t, const char *format, ...);
/* A JSON string, quoted and escaped. */
void text_string(Text *t, const char *s);
/* A JSON number that stays a Float in BioLang: 4 is written 4.0. */
void text_float(Text *t, double x);
/* An array of floats / ints / strings. */
void text_floats(Text *t, const double *xs, size_t n);
void text_ints(Text *t, const long long *xs, size_t n);
void text_strings(Text *t, const char *const *xs, size_t n);
void text_clear(Text *t);
/* A value BioLang returned, written back as wire JSON (to send it again). */
void text_json(Text *t, const Json *value);
/* The same as a malloc'd string; free it. */
char *to_wire(const Json *value);

/* The repository root (forward slashes), found by walking up from the
 * working directory to the first folder holding data/ and expected/. */
const char *root(void);
/* root() + "/" + relative, in one of a few rotating static buffers. */
const char *repo(const char *relative);
/* Creates a folder and its parents. */
void make_dirs(const char *path);
/* A whole file, malloc'd and NUL-terminated; stops the program on failure. */
char *read_file(const char *path);

/* Prints a list (of ints, strings, lists...) as the samples do: [a, b, c]. */
void print_list(const Json *list);
/* Points records[i] at the items of a list and sorts them by a string
 * field (e.g. count_by's "key"); returns how many, at most max. */
size_t sorted_records(const Json *list, const char *field, const Json **records, size_t max);
/* Sorts C strings in place, by strcmp. */
void sort_strings(const char **items, size_t n);

/* "%.3e" with at least two exponent digits (1.235e-05), in one of a few
 * rotating static buffers. */
const char *sci(double x);

#endif
