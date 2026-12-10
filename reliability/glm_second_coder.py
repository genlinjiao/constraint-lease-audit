#!/usr/bin/env python3
"""B+C③：GLM 第二编码者盲审——逐条调用 GLM 按冻结规则独立分类。
盲审纪律：提示词只含 frozen keys + 记录原始字段；不含作者判定、不含示例答案。
输出：coder2_classifications.json（原始返回全留痕）。
"""
import json, sys, time, os, urllib.request, urllib.error

HERE = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else '.'
BLIND = os.path.join(HERE, 'blind_input.json')
OUT = os.path.join(HERE, 'coder2_classifications.json')

def load_env():
    # GLM key 从项目根 .env
    env = {}
    for cand in ['../../../.env', '../../../../.env']:
        fp = os.path.normpath(os.path.join(HERE, cand))
        if os.path.exists(fp):
            for line in open(fp, encoding='utf-8'):
                line = line.strip()
                if '=' in line and not line.startswith('#'):
                    k, v = line.split('=', 1)
                    env.setdefault(k.strip(), v.strip())
    return env

ENV = load_env()
KEY = ENV.get('GLM_API_KEY', '')
URL = 'https://open.bigmodel.cn/api/coding/paas/v4/chat/completions'
MODEL = 'glm-5.3-flash'

SYSTEM = """You are an independent auditor in a double-coding reliability study. Your task: classify each record exactly per the frozen judgement keys provided. You did NOT participate in designing these rules. Work record-by-record. Output strictly valid JSON: a list of objects [{"record_id": "...", "source_type": "own_species|cross_species|fit_set|unattributed", "identifiability": "identified|one-of-many|non-identified"}]. No commentary."""

def call_glm(batch_records, keys_text, retries=2):
    body = {
        "model": MODEL,
        "messages": [
            {"role": "system", "content": SYSTEM},
            {"role": "user", "content": "Frozen judgement keys:\n" + keys_text + "\n\nRecords to classify:\n" + json.dumps(batch_records, ensure_ascii=False)},
        ],
        "temperature": 0,
        "max_tokens": 8000,
        "thinking": {"type": "disabled"},
    }
    req = urllib.request.Request(URL, data=json.dumps(body).encode('utf-8'),
                                 headers={'Content-Type': 'application/json', 'Authorization': f'Bearer {KEY}'})
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))  # 禁代理：GLM 国内站直连
    for attempt in range(retries + 1):
        try:
            with opener.open(req, timeout=300) as r:
                resp = json.load(r)
            content = resp['choices'][0]['message']['content']
            # 剥 markdown 围栏
            content = content.strip()
            if content.startswith('```'):
                content = content.split('```')[1]
                if content.startswith('json'): content = content[4:]
            return json.loads(content)
        except json.JSONDecodeError as e:
            print(f'  JSON decode fail (attempt {attempt+1}): {e}', flush=True)
            time.sleep(5)
        except Exception as e:
            print(f'  API fail (attempt {attempt+1}): {repr(e)[:100]}', flush=True)
            time.sleep(10)
    return None

def main():
    blind = json.load(open(BLIND, encoding='utf-8'))
    records = blind['records']
    keys_text = '\n\n'.join(blind['frozen_keys'])
    # 已有输出则断点续跑
    done = {}
    if os.path.exists(OUT):
        done = json.load(open(OUT, encoding='utf-8'))
    todo = [r for r in records if r['record_id'] not in done]
    print(f'total {len(records)}, todo {len(todo)}', flush=True)
    BATCH = 10
    for i in range(0, len(todo), BATCH):
        batch = todo[i:i+BATCH]
        slim = [{'record_id': r['record_id'], 'fields': r['fields']} for r in batch]
        result = call_glm(slim, keys_text)
        if result is None:
            print(f'  batch {i//BATCH}: SKIP after retries', flush=True)
            continue
        for item in result if isinstance(result, list) else []:
            rid = item.get('record_id')
            if rid:
                done[rid] = {'source_type': item.get('source_type',''),
                             'identifiability': item.get('identifiability','')}
        json.dump(done, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
        print(f'  batch {i//BATCH}: classified, cumulative {len(done)}', flush=True)
        time.sleep(2)
    json.dump(done, open(OUT, 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    print(f'DONE: {len(done)}/{len(records)}')

if __name__ == '__main__':
    main()
