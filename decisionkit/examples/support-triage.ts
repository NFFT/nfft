/**
 * Support-ticket triage with a hosted primary, a hosted fallback and a local
 * last resort. Run with: GEMINI_API_KEY=… TYPESAFE_API_KEY=… npx tsx examples/support-triage.ts
 */
import { AllTargetsFailedError, DecisionError, createDecisionClient, q } from '../src/index.js';

const decisions = createDecisionClient({
  providers: {
    gemini: { type: 'gemini' },
    jev: { type: 'jev' },
    local: { type: 'ollama', defaultModel: 'nimble' },
  },
  route: process.env['DECISION_ROUTE'] ?? 'gemini, jev/jev-1.14.0, local',
  attemptTimeoutMs: 5_000,
  timeoutMs: 15_000,
  hooks: {
    onFallback: (e) => console.warn(`[decisions] ${e.from.label} failed (${e.error.code}); trying ${e.to.label}`),
  },
});

const ticket = {
  subject: 'Charged twice this month',
  body: 'I see two charges of $49 on my card for August. I only have one account. Please fix this ASAP.',
};

try {
  const { answers, target, durationMs } = await decisions.decide({
    input: [{ type: 'json', data: ticket }],
    questions: {
      billing: q.boolean('Is this ticket about billing?'),
      duplicate: q.boolean('Is the customer reporting a duplicate charge?', {
        trueDescription: 'the same amount was charged more than once',
      }),
      tone: q.choice("What is the customer's tone?", ['calm', 'frustrated', 'angry']),
      urgency: q.score('How urgent is this ticket?', ['can wait', 'this week', 'today']),
    },
  });

  console.log(`answered by ${target} in ${durationMs} ms`);
  if (answers.billing.probability > 0.8 && answers.duplicate.value) console.log('→ route to billing: refund duplicate');
  console.log(`tone: ${answers.tone.choice} (${(answers.tone.confidence * 100).toFixed(0)}%)`);
  console.log(`urgency: ${answers.urgency.label} (expected level ${answers.urgency.score.toFixed(2)})`);
} catch (error) {
  if (error instanceof AllTargetsFailedError) {
    console.error('No decision provider could answer:');
    for (const a of error.attempts) console.error(` - ${a.target} #${a.attempt}: ${a.error?.code} ${a.error?.message}`);
    process.exitCode = 1;
  } else if (error instanceof DecisionError && error.code === 'timeout') {
    // The call's own 15 s budget ran out before any target answered.
    console.error(`No decision within the time budget: ${error.message}`);
    process.exitCode = 1;
  } else throw error;
}
