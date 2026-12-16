/* json.c: see json.h. A recursive-descent reader, enough for BioLang's results. */
#include "json.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    const char *p;
    int depth;
} Reader;

static Json *read_value(Reader *r);

static void skip_space(Reader *r) {
    while (*r->p == ' ' || *r->p == '\t' || *r->p == '\n' || *r->p == '\r') r->p++;
}

static Json *node(JsonType type) {
    Json *j = calloc(1, sizeof(Json));
    if (j) j->type = type;
    return j;
}

static int append(Json *parent, char *key, Json *child) {
    Json **items = realloc(parent->items, (parent->count + 1) * sizeof(Json *));
    if (!items) return 0;
    parent->items = items;
    if (parent->type == J_OBJECT) {
        char **keys = realloc(parent->keys, (parent->count + 1) * sizeof(char *));
        if (!keys) return 0;
        parent->keys = keys;
        parent->keys[parent->count] = key;
    }
    parent->items[parent->count++] = child;
    return 1;
}

static void put_utf8(char **out, unsigned long cp) {
    char *o = *out;
    if (cp < 0x80) {
        *o++ = (char)cp;
    } else if (cp < 0x800) {
        *o++ = (char)(0xC0 | (cp >> 6));
        *o++ = (char)(0x80 | (cp & 0x3F));
    } else if (cp < 0x10000) {
        *o++ = (char)(0xE0 | (cp >> 12));
        *o++ = (char)(0x80 | ((cp >> 6) & 0x3F));
        *o++ = (char)(0x80 | (cp & 0x3F));
    } else {
        *o++ = (char)(0xF0 | (cp >> 18));
        *o++ = (char)(0x80 | ((cp >> 12) & 0x3F));
        *o++ = (char)(0x80 | ((cp >> 6) & 0x3F));
        *o++ = (char)(0x80 | (cp & 0x3F));
    }
    *out = o;
}

static int hex4(const char *p, unsigned long *value) {
    unsigned long v = 0;
    for (int i = 0; i < 4; i++) {
        char c = p[i];
        v <<= 4;
        if (c >= '0' && c <= '9') v |= (unsigned long)(c - '0');
        else if (c >= 'a' && c <= 'f') v |= (unsigned long)(c - 'a' + 10);
        else if (c >= 'A' && c <= 'F') v |= (unsigned long)(c - 'A' + 10);
        else return 0;
    }
    *value = v;
    return 1;
}

/* Reads a string after its opening quote; the result is malloc'd. */
static char *read_string(Reader *r) {
    const char *start = r->p;
    size_t span = 0;
    while (start[span] && start[span] != '"') span += (start[span] == '\\' && start[span + 1]) ? 2 : 1;
    if (start[span] != '"') return NULL;
    char *text = malloc(span + 1); /* escapes only shrink */
    if (!text) return NULL;
    char *o = text;
    while (*r->p != '"') {
        char c = *r->p++;
        if (c != '\\') {
            *o++ = c;
            continue;
        }
        c = *r->p++;
        switch (c) {
        case '"': *o++ = '"'; break;
        case '\\': *o++ = '\\'; break;
        case '/': *o++ = '/'; break;
        case 'b': *o++ = '\b'; break;
        case 'f': *o++ = '\f'; break;
        case 'n': *o++ = '\n'; break;
        case 'r': *o++ = '\r'; break;
        case 't': *o++ = '\t'; break;
        case 'u': {
            unsigned long cp, low;
            if (!hex4(r->p, &cp)) goto bad;
            r->p += 4;
            if (cp >= 0xD800 && cp < 0xDC00 && r->p[0] == '\\' && r->p[1] == 'u' && hex4(r->p + 2, &low)) {
                cp = 0x10000 + ((cp - 0xD800) << 10) + (low - 0xDC00);
                r->p += 6;
            }
            put_utf8(&o, cp);
            break;
        }
        default: goto bad;
        }
    }
    r->p++; /* closing quote */
    *o = '\0';
    return text;
bad:
    free(text);
    return NULL;
}

static Json *read_number(Reader *r) {
    const char *start = r->p;
    char *end;
    double value = strtod(start, &end);
    if (end == start) return NULL;
    Json *j = node(J_NUMBER);
    if (!j) return NULL;
    j->number = value;
    j->is_integer = 1;
    for (const char *c = start; c < end; c++)
        if (*c == '.' || *c == 'e' || *c == 'E') j->is_integer = 0;
    if (j->is_integer) j->integer = strtoll(start, NULL, 10);
    r->p = end;
    return j;
}

static Json *read_value(Reader *r) {
    if (++r->depth > 500) return NULL;
    skip_space(r);
    Json *j = NULL;
    char c = *r->p;
    if (c == '{' || c == '[') {
        char close = c == '{' ? '}' : ']';
        j = node(c == '{' ? J_OBJECT : J_ARRAY);
        if (!j) return NULL;
        r->p++;
        skip_space(r);
        if (*r->p == close) {
            r->p++;
        } else {
            for (;;) {
                char *key = NULL;
                skip_space(r);
                if (j->type == J_OBJECT) {
                    if (*r->p != '"') goto bad;
                    r->p++;
                    key = read_string(r);
                    if (!key) goto bad;
                    skip_space(r);
                    if (*r->p != ':') { free(key); goto bad; }
                    r->p++;
                }
                Json *child = read_value(r);
                if (!child || !append(j, key, child)) { free(key); json_free(child); goto bad; }
                skip_space(r);
                if (*r->p == ',') { r->p++; continue; }
                if (*r->p == close) { r->p++; break; }
                goto bad;
            }
        }
    } else if (c == '"') {
        r->p++;
        char *text = read_string(r);
        if (!text) return NULL;
        j = node(J_STRING);
        if (!j) { free(text); return NULL; }
        j->string = text;
    } else if (strncmp(r->p, "true", 4) == 0 || strncmp(r->p, "false", 5) == 0) {
        j = node(J_BOOL);
        if (!j) return NULL;
        j->boolean = c == 't';
        r->p += j->boolean ? 4 : 5;
    } else if (strncmp(r->p, "null", 4) == 0) {
        j = node(J_NULL);
        r->p += 4;
    } else {
        j = read_number(r);
    }
    r->depth--;
    return j;
bad:
    json_free(j);
    return NULL;
}

Json *json_parse(const char *text) {
    if (!text) return NULL;
    Reader r = {text, 0};
    Json *j = read_value(&r);
    if (!j) return NULL;
    skip_space(&r);
    if (*r.p) { json_free(j); return NULL; }
    return j;
}

void json_free(Json *json) {
    if (!json) return;
    for (size_t i = 0; i < json->count; i++) {
        json_free(json->items[i]);
        if (json->keys) free(json->keys[i]);
    }
    free(json->items);
    free(json->keys);
    free(json->string);
    free(json);
}

/* The body of a one-key {"$tag": body} object, or NULL. */
static const Json *tagged(const Json *v, const char *tag) {
    if (v && v->type == J_OBJECT && v->count == 1 && strcmp(v->keys[0], tag) == 0) return v->items[0];
    return NULL;
}

const Json *jfields(const Json *value) {
    const Json *body = tagged(value, "$record");
    if (!body) body = tagged(value, "$map");
    return body ? body : value;
}

const Json *jget(const Json *object, const char *key) {
    object = jfields(object);
    if (!object || object->type != J_OBJECT) return NULL;
    for (size_t i = 0; i < object->count; i++)
        if (strcmp(object->keys[i], key) == 0) return object->items[i];
    return NULL;
}

static const Json *as_array(const Json *v) {
    const Json *body = tagged(v, "$set");
    if (!body) body = tagged(v, "$tuple");
    if (body) v = body;
    return v && v->type == J_ARRAY ? v : NULL;
}

const Json *jat(const Json *array, size_t i) {
    const Json *a = as_array(array);
    return a && i < a->count ? a->items[i] : NULL;
}

size_t jlen(const Json *value) {
    const Json *table = tagged(value, "$table");
    if (table) return jlen(jget(table, "rows"));
    const Json *a = as_array(value);
    return a ? a->count : 0;
}

double jnum(const Json *value) {
    const Json *special = tagged(value, "$float");
    if (special && special->type == J_STRING) {
        if (strcmp(special->string, "NaN") == 0) return NAN;
        return special->string[0] == '-' ? -INFINITY : INFINITY;
    }
    return value && value->type == J_NUMBER ? value->number : NAN;
}

long long jint(const Json *value) {
    if (!value || value->type != J_NUMBER) return 0;
    return value->is_integer ? value->integer : (long long)value->number;
}

const char *jstr(const Json *value) {
    const char *tags[] = {"$dna", "$rna", "$protein"};
    for (int i = 0; i < 3; i++) {
        const Json *body = tagged(value, tags[i]);
        if (body) value = body;
    }
    return value && value->type == J_STRING ? value->string : "";
}

int jbool(const Json *value) { return value && value->type == J_BOOL && value->boolean; }

int jnil(const Json *value) { return !value || value->type == J_NULL; }

int jcol(const Json *table, const char *column) {
    const Json *columns = jget(tagged(table, "$table"), "columns");
    for (size_t i = 0; i < jlen(columns); i++)
        if (strcmp(jstr(jat(columns, i)), column) == 0) return (int)i;
    return -1;
}

const Json *jcell(const Json *table, size_t row, const char *column) {
    int c = jcol(table, column);
    if (c < 0) return NULL;
    return jat(jat(jget(tagged(table, "$table"), "rows"), row), (size_t)c);
}
