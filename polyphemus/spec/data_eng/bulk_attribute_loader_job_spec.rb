describe BulkAttributeLoaderJob do
  def labors_config(models)
    {
      'project_name' => 'labors',
      'config_id' => 1,
      'version_number' => 1,
      'config' => {
        'models' => models
      }
    }
  end

  def subject_script(attribute_name:, identifier_match:, value:)
    {
      'subject' => {
        'scripts' => [
          {
            'attribute_name' => attribute_name,
            'identifier_match' => identifier_match,
            'value' => value
          }
        ]
      }
    }
  end

  let(:templates) do
    {
      'subject' => {
        'template' => {
          'name' => 'subject',
          'identifier' => 'name',
          'attributes' => {
            'name' => { 'attribute_type' => 'identifier' },
            'cohort' => { 'attribute_type' => 'string' },
            'enrolled' => { 'attribute_type' => 'boolean' },
            'age' => { 'attribute_type' => 'integer' },
            'score' => { 'attribute_type' => 'float' }
          }
        }
      }
    }
  end

  let(:documents) do
    {
      'SCG-1' => { 'cohort' => 'old', 'enrolled' => false, 'age' => 1, 'score' => 1.5 },
      'SCC-2' => { 'cohort' => 'A', 'enrolled' => true, 'age' => 4, 'score' => 2.0 },
      'OTHER' => { 'cohort' => 'old', 'enrolled' => false, 'age' => 9, 'score' => 3.0 }
    }
  end

  let(:runtime_config) do
    { 'config' => { 'commit' => false, 'debug' => false } }
  end

  let(:run_id) { '1234567890' }

  def run_job(config, runtime = runtime_config)
    BulkAttributeLoaderJob.new(TEST_TOKEN, config, runtime).execute
  end

  def query_answer(identifier_match, attribute_name)
    regex = Regexp.new(identifier_match)
    documents.select { |id, _| regex.match?(id) }.map do |id, doc|
      [id, doc[attribute_name]]
    end
  rescue RegexpError
    nil
  end

  before do
    ENV['TOKEN'] = TEST_TOKEN
    ENV['KUBE_ID'] = run_id

    stub_request(:post, "#{MAGMA_HOST}/retrieve").to_return(
      body: { models: templates }.to_json,
      headers: { 'Content-Type' => 'application/json' }
    )

    stub_request(:post, "#{MAGMA_HOST}/query").to_return do |request|
      body = JSON.parse(request.body)
      query = body['query']
      identifier_match = query[1][2]
      attribute_name = query[3]
      answer = query_answer(identifier_match, attribute_name)

      if answer.nil?
        {
          status: 422,
          body: { errors: ["invalid regular expression: #{identifier_match}"] }.to_json,
          headers: { 'Content-Type' => 'application/json' }
        }
      else
        {
          body: {
            answer: answer,
            type: 'Array',
            format: ["labors::#{query[0]}#name", "labors::#{query[0]}##{attribute_name}"]
          }.to_json,
          headers: { 'Content-Type' => 'application/json' }
        }
      end
    end

    stub_magma_update_dry_run
    stub_request(:post, "#{POLYPHEMUS_HOST}/api/workflows/labors/run/update/#{run_id}").to_return(body: '{}')
  end

  it 'queries identifiers matching the regex and updates only records whose value differs' do
    config = labors_config(subject_script(
      attribute_name: 'cohort',
      identifier_match: 'SCG|SCC',
      value: 'A'
    ))

    expect { run_job(config) }.to output(
      include("1 matched record(s) had 'cohort' UPDATED to 'A'")
        .and include('Identifiers: SCG-1')
        .and include("1 matched record(s) UNCHANGED; 'cohort' already matched 'A'")
        .and include('Identifiers: SCC-2')
        .and include('Committed to Magma: false (your changes are NOT saved to Magma - DRY RUN)')
    ).to_stdout

    expect(WebMock).to have_requested(:post, "#{MAGMA_HOST}/query").with(
      body: hash_including(
        project_name: 'labors',
        query: ['subject', ['::identifier', '::matches', 'SCG|SCC'], '::all', 'cohort']
      )
    )
    expect(WebMock).to have_requested(:post, /#{MAGMA_HOST}\/update/).with(
      body: hash_including(
        dry_run: true,
        revisions: {
          'subject' => {
            'SCG-1' => { 'cohort' => 'A' }
          }
        }
      )
    )
  end

  it 'commits to Magma when the runtime commit flag is set' do
    config = labors_config(subject_script(
      attribute_name: 'cohort',
      identifier_match: 'SCG-1',
      value: 'B'
    ))

    expect {
      run_job(config, 'config' => { 'commit' => true })
    }.to output(include('Committed to Magma: true (your changes are saved to Magma)')).to_stdout

    expect(WebMock).to have_requested(:post, /#{MAGMA_HOST}\/update/).with(
      body: hash_including(dry_run: false)
    )
  end

  it 'casts integer and boolean values from the form before comparing and updating' do
    age_config = labors_config(subject_script(
      attribute_name: 'age',
      identifier_match: 'SCG|SCC|OTHER',
      value: '4'
    ))

    expect { run_job(age_config) }.to output(
      include("2 matched record(s) had 'age' UPDATED to '4'")
        .and include("1 matched record(s) UNCHANGED; 'age' already matched '4'")
    ).to_stdout

    expect(WebMock).to have_requested(:post, /#{MAGMA_HOST}\/update/).with(
      body: hash_including(
        revisions: {
          'subject' => {
            'SCG-1' => { 'age' => 4 },
            'OTHER' => { 'age' => 4 }
          }
        }
      )
    )

    enrolled_config = labors_config(subject_script(
      attribute_name: 'enrolled',
      identifier_match: '^OTHER$',
      value: 'true'
    ))

    run_job(enrolled_config)
    expect(WebMock).to have_requested(:post, /#{MAGMA_HOST}\/update/).with(
      body: hash_including(
        revisions: {
          'subject' => {
            'OTHER' => { 'enrolled' => true }
          }
        }
      )
    )
  end

  it 'rejects a script with an empty identifier_match and does not update Magma' do
    config = labors_config(subject_script(
      attribute_name: 'age',
      identifier_match: '',
      value: '4'
    ))

    expect {
      expect { run_job(config) }.to output(
        include('subject script 1 is missing identifier_match.')
          .and include('Committed to Magma: false (ERROR, nothing was saved)')
      ).to_stdout
    }.to raise_error(/missing identifier_match/)

    expect(WebMock).not_to have_requested(:post, /#{MAGMA_HOST}\/update/)
  end

  it 'does not update Magma when the identifier query fails' do
    config = labors_config(subject_script(
      attribute_name: 'cohort',
      identifier_match: '(unclosed',
      value: 'A'
    ))

    expect {
      expect { run_job(config) }.to output(
        include('records query failed')
          .and include('Committed to Magma: false (ERROR, nothing was saved)')
      ).to_stdout
    }.to raise_error(/records query failed/)

    expect(WebMock).not_to have_requested(:post, /#{MAGMA_HOST}\/update/)
  end

  it 'does not call update when every match is already set' do
    config = labors_config(subject_script(
      attribute_name: 'cohort',
      identifier_match: '^SCC-2$',
      value: 'A'
    ))

    expect { run_job(config) }.to output(
      include("1 matched record(s) UNCHANGED; 'cohort' already matched 'A'")
        .and include('Identifiers: SCC-2')
    ).to_stdout

    expect(WebMock).not_to have_requested(:post, /#{MAGMA_HOST}\/update/)
  end

  context 'debug identifiers' do
    let(:documents) do
      (1..6).each_with_object({}) do |n, docs|
        docs["SCG-#{n}"] = { 'cohort' => 'old', 'enrolled' => false, 'age' => n, 'score' => 1.0 }
      end
    end

    let(:config) do
      labors_config(subject_script(
        attribute_name: 'cohort',
        identifier_match: 'SCG-',
        value: 'A'
      ))
    end

    it 'lists only the first five updated identifiers unless debug is set' do
      expect { run_job(config) }.to output(
        include("6 matched record(s) had 'cohort' UPDATED to 'A'")
          .and include('Identifiers: SCG-1, SCG-2, SCG-3, SCG-4, SCG-5, ...')
      ).to_stdout

      expect {
        run_job(config, 'config' => { 'commit' => false, 'debug' => true })
      }.to output(
        include('Identifiers: SCG-1, SCG-2, SCG-3, SCG-4, SCG-5, SCG-6')
      ).to_stdout
    end
  end
end
