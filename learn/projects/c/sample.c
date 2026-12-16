/* sample.c: see sample.h. */
#include "sample.h"

#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

#ifdef _WIN32
#include <direct.h>
#define getcwd _getcwd
#define make_dir(p) _mkdir(p)
#else
#include <unistd.h>
#define make_dir(p) mkdir((p), 0755)
#endif

uint64_t open_session(void) {
    if (bl_interface_version() != 1) {
        fprintf(stderr, "this library speaks interface %u; the samples speak 1\n", bl_interface_version());
        exit(1);
    }
    uint64_t session = bl_session_open();
    if (session == 0) {
        fprintf(stderr, "the BioLang engine could not open a session\n");
        exit(1);
    }
    return session;
}

/* Parses a result, frees the library's string, prints the output, and
 * returns the value; NULL with kind and message filled in on an error. */
static Json *take(char *result, char kind[64], char message[512]) {
    if (!result) {
        snprintf(kind, 64, "NoResult");
        snprintf(message, 512, "the BioLang library returned no result");
        return NULL;
    }
    Json *json = json_parse(result);
    bl_string_free(result);
    if (!json) {
        snprintf(kind, 64, "JsonError");
        snprintf(message, 512, "the result is not valid JSON");
        return NULL;
    }
    const char *output = jstr(jget(json, "output"));
    if (*output) fputs(output, stdout);
    Json *value = NULL;
    if (jbool(jget(json, "ok"))) {
        /* Detach the value from the result so the rest can be freed. */
        for (size_t i = 0; i < json->count; i++) {
            if (strcmp(json->keys[i], "value") == 0) {
                value = json->items[i];
                json->items[i] = NULL;
            }
        }
        if (!value) value = json_parse("null");
    } else {
        const Json *error = jget(json, "error");
        snprintf(kind, 64, "%s", jstr(jget(error, "kind")));
        snprintf(message, 512, "%s", jstr(jget(error, "message")));
    }
    json_free(json);
    return value;
}

static Json *must(char *result) {
    char kind[64], message[512];
    Json *value = take(result, kind, message);
    if (!value) {
        fflush(stdout);
        fprintf(stderr, "BioLang %s: %s\n", kind, message);
        exit(1);
    }
    return value;
}

Json *eval(uint64_t session, const char *source) { return must(bl_eval(session, source)); }

Json *call(uint64_t session, const char *name, const char *arguments) {
    return must(bl_call(session, name, arguments));
}

void set(uint64_t session, const char *name, const char *value) {
    json_free(must(bl_set(session, name, value)));
}

static char *vformat(const char *format, va_list args) {
    va_list copy;
    va_copy(copy, args);
    int n = vsnprintf(NULL, 0, format, copy);
    va_end(copy);
    char *text = malloc((size_t)(n < 0 ? 0 : n) + 1);
    if (!text) exit(1);
    vsnprintf(text, (size_t)n + 1, format, args);
    return text;
}

Json *evalf(uint64_t session, const char *format, ...) {
    va_list args;
    va_start(args, format);
    char *source = vformat(format, args);
    va_end(args);
    Json *value = eval(session, source);
    free(source);
    return value;
}

Json *callf(uint64_t session, const char *name, const char *format, ...) {
    va_list args;
    va_start(args, format);
    char *arguments = vformat(format, args);
    va_end(args);
    Json *value = call(session, name, arguments);
    free(arguments);
    return value;
}

Json *call_on(uint64_t session, const char *name, const Json *value, const char *more) {
    char *wire = to_wire(value);
    Json *result = callf(session, name, "[%s%s]", wire, more);
    free(wire);
    return result;
}

Json *try_eval(uint64_t session, const char *source, char kind[64]) {
    char k[64], message[512];
    Json *value = take(bl_eval(session, source), k, message);
    if (!value && kind) snprintf(kind, 64, "%s", k);
    return value;
}

Json *try_call(uint64_t session, const char *name, const char *arguments, char kind[64]) {
    char k[64], message[512];
    Json *value = take(bl_call(session, name, arguments), k, message);
    if (!value && kind) snprintf(kind, 64, "%s", k);
    return value;
}

static void reserve(Text *t, size_t extra) {
    if (t->length + extra + 1 <= t->capacity) return;
    size_t capacity = t->capacity ? t->capacity : 256;
    while (capacity < t->length + extra + 1) capacity *= 2;
    char *data = realloc(t->data, capacity);
    if (!data) {
        fprintf(stderr, "out of memory\n");
        exit(1);
    }
    t->data = data;
    t->capacity = capacity;
}

void text_printf(Text *t, const char *format, ...) {
    va_list args;
    va_start(args, format);
    int n = vsnprintf(NULL, 0, format, args);
    va_end(args);
    if (n < 0) return;
    reserve(t, (size_t)n);
    va_start(args, format);
    vsnprintf(t->data + t->length, (size_t)n + 1, format, args);
    va_end(args);
    t->length += (size_t)n;
}

void text_string(Text *t, const char *s) {
    text_printf(t, "\"");
    for (; *s; s++) {
        unsigned char c = (unsigned char)*s;
        if (c == '"' || c == '\\') text_printf(t, "\\%c", c);
        else if (c == '\n') text_printf(t, "\\n");
        else if (c == '\t') text_printf(t, "\\t");
        else if (c == '\r') text_printf(t, "\\r");
        else if (c < 0x20) text_printf(t, "\\u%04x", c);
        else text_printf(t, "%c", c);
    }
    text_printf(t, "\"");
}

void text_float(Text *t, double x) {
    if (isnan(x)) {
        text_printf(t, "{\"$float\":\"NaN\"}");
        return;
    }
    if (isinf(x)) {
        text_printf(t, "{\"$float\":\"%s\"}", x > 0 ? "Infinity" : "-Infinity");
        return;
    }
    char buffer[40];
    snprintf(buffer, sizeof buffer, "%.17g", x);
    /* 4 would arrive as an Int; 4.0 stays a Float. */
    if (!strpbrk(buffer, ".eE")) strcat(buffer, ".0");
    text_printf(t, "%s", buffer);
}

void text_floats(Text *t, const double *xs, size_t n) {
    text_printf(t, "[");
    for (size_t i = 0; i < n; i++) {
        if (i) text_printf(t, ",");
        text_float(t, xs[i]);
    }
    text_printf(t, "]");
}

void text_ints(Text *t, const long long *xs, size_t n) {
    text_printf(t, "[");
    for (size_t i = 0; i < n; i++) text_printf(t, i ? ",%lld" : "%lld", xs[i]);
    text_printf(t, "]");
}

void text_strings(Text *t, const char *const *xs, size_t n) {
    text_printf(t, "[");
    for (size_t i = 0; i < n; i++) {
        if (i) text_printf(t, ",");
        text_string(t, xs[i]);
    }
    text_printf(t, "]");
}

void text_json(Text *t, const Json *v) {
    if (!v) {
        text_printf(t, "null");
        return;
    }
    switch (v->type) {
    case J_NULL: text_printf(t, "null"); break;
    case J_BOOL: text_printf(t, v->boolean ? "true" : "false"); break;
    case J_NUMBER:
        if (v->is_integer) text_printf(t, "%lld", v->integer);
        else text_float(t, v->number);
        break;
    case J_STRING: text_string(t, v->string); break;
    case J_ARRAY:
    case J_OBJECT:
        text_printf(t, v->type == J_ARRAY ? "[" : "{");
        for (size_t i = 0; i < v->count; i++) {
            if (i) text_printf(t, ",");
            if (v->type == J_OBJECT) {
                text_string(t, v->keys[i]);
                text_printf(t, ":");
            }
            text_json(t, v->items[i]);
        }
        text_printf(t, v->type == J_ARRAY ? "]" : "}");
        break;
    }
}

char *to_wire(const Json *value) {
    Text t = {0};
    text_json(&t, value);
    return t.data;
}

void text_clear(Text *t) {
    t->length = 0;
    if (t->data) t->data[0] = '\0';
}

static int is_dir(const char *path) {
    struct stat info;
    return stat(path, &info) == 0 && (info.st_mode & S_IFMT) == S_IFDIR;
}

const char *root(void) {
    static char found[4096];
    if (found[0]) return found;
    char dir[4096], probe[4200];
    if (!getcwd(dir, sizeof dir)) {
        fprintf(stderr, "cannot read the working directory\n");
        exit(1);
    }
    for (char *c = dir; *c; c++)
        if (*c == '\\') *c = '/';
    for (;;) {
        snprintf(probe, sizeof probe, "%s/data", dir);
        int has_data = is_dir(probe);
        snprintf(probe, sizeof probe, "%s/expected", dir);
        if (has_data && is_dir(probe)) break;
        char *slash = strrchr(dir, '/');
        if (!slash || slash == dir || (slash == dir + 2 && dir[1] == ':')) {
            fprintf(stderr, "run the samples from inside the biolang-samples repository\n");
            exit(1);
        }
        *slash = '\0';
    }
    snprintf(found, sizeof found, "%s", dir);
    return found;
}

const char *repo(const char *relative) {
    static char buffers[8][4200];
    static int next;
    char *b = buffers[next++ % 8];
    snprintf(b, sizeof buffers[0], "%s/%s", root(), relative);
    return b;
}

void make_dirs(const char *path) {
    char partial[4200];
    snprintf(partial, sizeof partial, "%s", path);
    for (char *c = partial + 1; *c; c++) {
        if (*c == '/' || *c == '\\') {
            char keep = *c;
            *c = '\0';
            if (!is_dir(partial)) make_dir(partial);
            *c = keep;
        }
    }
    if (!is_dir(partial)) make_dir(partial);
}

char *read_file(const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) {
        fprintf(stderr, "cannot open %s\n", path);
        exit(1);
    }
    Text t = {0};
    char chunk[65536];
    size_t n;
    while ((n = fread(chunk, 1, sizeof chunk, f)) > 0) {
        reserve(&t, n);
        memcpy(t.data + t.length, chunk, n);
        t.length += n;
    }
    fclose(f);
    reserve(&t, 0);
    t.data[t.length] = '\0';
    return t.data;
}

void print_list(const Json *list) {
    printf("[");
    for (size_t i = 0; i < jlen(list); i++) {
        const Json *item = jat(list, i);
        if (i) printf(", ");
        if (item->type == J_NUMBER && item->is_integer) printf("%lld", item->integer);
        else if (item->type == J_NUMBER) printf("%.4f", item->number);
        else if (item->type == J_BOOL) printf("%s", item->boolean ? "true" : "false");
        else if (item->type == J_NULL) printf("NA");
        else if (jlen(item) || item->type == J_ARRAY) print_list(item);
        else printf("%s", jstr(item));
    }
    printf("]");
}

static const char *sort_field;

static int compare_records(const void *a, const void *b) {
    return strcmp(jstr(jget(*(const Json *const *)a, sort_field)), jstr(jget(*(const Json *const *)b, sort_field)));
}

size_t sorted_records(const Json *list, const char *field, const Json **records, size_t max) {
    size_t n = jlen(list) < max ? jlen(list) : max;
    for (size_t i = 0; i < n; i++) records[i] = jat(list, i);
    sort_field = field;
    qsort((void *)records, n, sizeof *records, compare_records);
    return n;
}

static int compare_strings(const void *a, const void *b) {
    return strcmp(*(const char *const *)a, *(const char *const *)b);
}

void sort_strings(const char **items, size_t n) { qsort((void *)items, n, sizeof *items, compare_strings); }

const char *sci(double x) {
    static char buffers[8][48];
    static int next;
    char *b = buffers[next++ % 8];
    char raw[40];
    snprintf(raw, sizeof raw, "%.3e", x);
    /* Some C runtimes write three exponent digits (1.235e-005); keep two. */
    char *e = strchr(raw, 'e');
    if (!e) {
        snprintf(b, 48, "%s", raw);
        return b;
    }
    char sign = e[1];
    const char *digits = e + 2;
    while (*digits == '0' && strlen(digits) > 2) digits++;
    *e = '\0';
    snprintf(b, 48, "%se%c%s", raw, sign, digits);
    return b;
}
