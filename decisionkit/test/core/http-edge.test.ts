/** URL joining and fetch-error edge cases found in review. */
import { describe, expect, it } from 'vitest';
import { appendPath, describeFetchError, joinUrl, retryAfterFromHeaders } from '../../src/core/http.js';

describe('http helpers', () => {
  it('describeFetchError keeps a non-Error (string) cause', () => {
    const e = new TypeError('fetch failed', { cause: 'getaddrinfo ENOTFOUND api.example' });
    expect(describeFetchError(e)).toBe('fetch failed (getaddrinfo ENOTFOUND api.example)');
    const nested = new TypeError('fetch failed', { cause: new Error('connect failed', { cause: 'ETIMEDOUT' }) });
    expect(describeFetchError(nested)).toBe('fetch failed (connect failed: ETIMEDOUT)');
  });

  it('describeFetchError keeps the code of an AggregateError cause (Happy Eyeballs: ECONNREFUSED on v4 and v6)', () => {
    const agg = Object.assign(
      new AggregateError([Object.assign(new Error('connect ECONNREFUSED ::1:11434'), { code: 'ECONNREFUSED' }), Object.assign(new Error('connect ECONNREFUSED 127.0.0.1:11434'), { code: 'ECONNREFUSED' })], ''),
      { code: 'ECONNREFUSED' },
    );
    const e = new TypeError('fetch failed', { cause: agg });
    expect(describeFetchError(e)).toContain('ECONNREFUSED');
  });

  it('appendPath: an explicit path with a query on a base with a query yields one query string', () => {
    const url = appendPath('https://gw.example/openai?api-version=2025-01-01', '/deployments/d1/decisions?tenant=7');
    expect(url).toBe('https://gw.example/openai/deployments/d1/decisions?tenant=7&api-version=2025-01-01');
    expect(appendPath('https://gw.example/openai', '/x?tenant=7')).toBe('https://gw.example/openai/x?tenant=7');
    expect(appendPath('https://gw.example/openai?v=1#frag', 'x')).toBe('https://gw.example/openai/x?v=1');
  });

  it('joinUrl keeps the base query after a deduplicated path', () => {
    expect(joinUrl('http://h:11434/v1?x=1', '/v1/systemone')).toBe('http://h:11434/v1/systemone?x=1');
    expect(joinUrl('http://h/v1/systemone/?x=1', '/v1/systemone')).toBe('http://h/v1/systemone?x=1');
  });

  it('describeFetchError survives a null or cyclic cause and does not repeat itself', () => {
    expect(describeFetchError(new TypeError('fetch failed', { cause: null }))).toBe('fetch failed');
    const loop = new Error('socket hang up') as Error & { cause?: unknown };
    loop.cause = loop;
    expect(describeFetchError(new TypeError('fetch failed', { cause: loop }))).toBe('fetch failed (socket hang up)');
    // Text already in the message, or already listed, is not added again.
    const same = new TypeError('fetch failed', { cause: new Error('fetch failed') });
    expect(describeFetchError(same)).toBe('fetch failed');
    const twice = new TypeError('fetch failed', { cause: new Error('ECONNRESET', { cause: Object.assign(new Error(''), { code: 'ECONNRESET' }) }) });
    expect(describeFetchError(twice)).toBe('fetch failed (ECONNRESET)');
    // A non-string code is not text.
    expect(describeFetchError(new TypeError('fetch failed', { cause: { code: 7 } }))).toBe('fetch failed');
  });

  it('a blank retry-after header is no advice, not a zero delay', () => {
    expect(retryAfterFromHeaders(new Headers({ 'retry-after-ms': ' ', 'retry-after': '2' }))).toBe(2000);
    expect(retryAfterFromHeaders(new Headers({ 'retry-after': ' ' }))).toBeUndefined();
  });
});
