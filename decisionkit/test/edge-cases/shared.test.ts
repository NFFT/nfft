/**
 * Provider-side parsing of what servers send back, and of media the caller
 * sends: tolerant of shapes it does not understand, never guessing from them.
 */
import { describe, expect, it } from 'vitest';
import { inlineMedia, parseErrorBody } from '../../src/providers/shared.js';

describe('RetryInfo delays', () => {
  it.each([[['2s']], [{ toString: () => '2s' }], [true]])('a retryDelay of %j (neither string nor number) is ignored', (retryDelay) => {
    const body = {
      error: { code: 429, message: 'm', status: 'RESOURCE_EXHAUSTED', details: [{ '@type': 'type.googleapis.com/google.rpc.RetryInfo', retryDelay }] },
    };
    expect(parseErrorBody(body).retryAfterMs).toBeUndefined();
  });
});

describe('image type detection', () => {
  it('reads only the header of a base64 payload, so damage further in does not hide a PNG', () => {
    const header = btoa(String.fromCharCode(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a, 0, 0, 0, 0x0d));
    expect(inlineMedia({ type: 'image', data: `${header}${'A'.repeat(40)}%%%%` })?.mimeType).toBe('image/png');
  });
});
